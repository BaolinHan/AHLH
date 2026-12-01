#!/usr/bin/env python3

"""
AHLH v1.4: Assembling Haplotype-resolved genomes with low heterozygosity.

Stage I (assemble / ahlh_assemble):
    hifiasm -> gfa2fasta -> purge_dups -> Flagger -> collapsed rescue
    -> ragtag scaffold (no ragtag correct) -> hap1+hap2 FASTA -> Juicebox .assembly
    -> juicer (.mnd) -> 3d-dna visualizer
    Outputs: *.Hapall.hic + *.Hapall.assembly, hap1 / hap2 contig FASTA.

Stage II (phase / ahlh_phase):
    mock AGP -> HapHiC juicer post -> minimap2 -> calc_chr_name_strand
    -> rename/orient -> split hap1/hap2 -> Hi-C heatmap
    Outputs: haplotype-resolved genome, hap1 / hap2 chromosome FASTA,
             hap12 combined FASTA, final Hi-C contact map.

Stage III (evaluate / ahlh_evaluate):
    hap1/hap2 chromosome FASTA + hap1/hap2 contig FASTA + HiFi reads
    -> Flagger (combined chromosomes) -> contig N50/N90
    -> KAT (hap1, hap2 and combined contigs) -> BUSCO (each contig set)
    -> yak HiFi QV (each contig set) -> LAI (each chromosome set).
    Outputs: Flagger prediction_summary_final.tsv, two contig Nx tables,
             three KAT spectra-cn plots, two BUSCO reports, two HiFi-QV
             reports and two chromosome LAI reports under AHLH/results/.
    Requires external Flagger image/alphaTsv, BUSCO lineage and
    LTR_FINDER_parallel. Switch-error is not calculated without Hi-C reads.

Other commands:
    check      Verify that dependencies of a given module are installed.

Recommended usage
-----------------
Stage I:
    AHLH.py assemble --prefix Sample \\
                     --hifi reads/Sample.hifi.fastq.gz \\
                     --hic1 hic/Sample.clean_R1.fq.gz \\
                     --hic2 hic/Sample.clean_R2.fq.gz \\
                     --reference Sample.chr.scaffold.fa \\
                     --outdir . \\
                     --activate_env ahlh \\
                     --flagger_sif /path/to/flaggerv1.1.0 \\
                     --juicer_dir     /path/to/juicer \\
                     --threed_dna_dir /path/to/3d-dna \\
                     --juicer_tools_jar /path/to/juicer_tools.jar \\
                     --threads 20 --flagger_threads 4 \\
                     --resume

Stage II (after Juicebox export -> *.review.assembly):
    AHLH.py phase --prefix Sample \\
                  --hap12_fasta Sample_hap12_ragtag.correct.fasta \\
                  --review_assembly Sample.Hapall.review.assembly \\
                  --hic Sample.Hapall.hic \\
                  --hic1 hic/Sample.clean_R1.fq.gz \\
                  --hic2 hic/Sample.clean_R2.fq.gz \\
                  --reference SLL_Heinz.fasta \\
                  --ploidy 2 --nchr 12 --threads 40 \\
                  --activate_env ahlh --haphic_dir /path/to/HapHiC

Stage III (evaluate the two assemblies after phase; inputs stay unchanged):
    python3 AHLH.py evaluate --prefix Sample \\
        --hap1-chr Sample.hap1.chr.fa \\
        --hap2-chr Sample.hap2.chr.fa \\
        --hap1-contigs Sample.hap1.addCollapsed.fa \\
        --hap2-contigs Sample.hap2.addCollapsed.fa \\
        --hifi reads/Sample.hifi.fastq.gz \\
        --lineage /path/to/embryophyta_odb12 \\
        --alpha-tsv /path/to/alphaTsv \\
        --flagger-sif /path/to/flaggerv1.1.0 \\
        --ltr-finder-parallel /path/to/LTR_FINDER_parallel \\
        --threads 24 --flagger-threads 4 --offline
    Results: AHLH/results/Sample/ (or --outdir DIR -> DIR/Sample/).
    See 'AHLH.py evaluate -h' for optional --skip / --force settings.

"""

import argparse
import subprocess
import sys

# Fail before parsing arguments or touching evaluation outputs. Activating a
# Conda environment *inside* the pipeline does not upgrade the Python that
# was used to launch this script (e.g. /usr/bin/python3 on cluster nodes).
if sys.version_info < (3, 8):
    sys.stderr.write(
        ("AHLH.py requires Python >= 3.8. Current interpreter: {} ({}).\n"
         "Activate the intended Conda environment before starting AHLH.py "
         "or run /path/to/your/env/bin/python AHLH.py <command> ...; "
         "--activate_env cannot change the Python interpreter already "
         "running the script.\n").format(sys.version.split()[0], sys.executable))
    raise SystemExit(2)

import shutil
import os
import glob
import logging
import time
import json
import re
import traceback
import signal
try:
    import fcntl
except ImportError:  # Windows
    fcntl = None
    import msvcrt
import shlex
import gzip
import collections
from datetime import datetime
from pathlib import Path


###############################################################################
#                              global constants                               #
###############################################################################

VERSION = "1.4"
STATUS_FILE = "ahlh_status.json"
STATUS_LOCK = "ahlh_status.lock"
LOG_DIR = "ahlh_logs"

DEPENDENCIES = {
    "assemble": [
        "hifiasm", "minimap2", "samtools", "meryl", "winnowmap", "bwa",
        "ragtag.py", "singularity",
        "pbcstat", "calcuts", "split_fa", "purge_dups", "get_seqs",
    ],
    "purge": [
        "pbcstat", "calcuts", "split_fa", "purge_dups", "get_seqs", "minimap2",
    ],
    "flagger": [
        "meryl", "winnowmap", "samtools", "singularity",
    ],
    "phase": [
        "minimap2", "bwa", "samblaster", "samtools", "haphic", "juicer",
    ],
    "evaluate": [
        "meryl", "winnowmap", "samtools", "kat", "busco", "yak",
        "gt", "LTR_retriever", "LTR_FINDER_parallel", "singularity",
    ],
}


class Unbuffered:
    """Flush every print immediately (useful for long-running tasks)."""

    def __init__(self, stream):
        self.stream = stream

    def write(self, data):
        self.stream.write(data)
        self.stream.flush()

    def writelines(self, datas):
        self.stream.writelines(datas)
        self.stream.flush()

    def __getattr__(self, attr):
        return getattr(self.stream, attr)


sys.stdout = Unbuffered(sys.stdout)
sys.stderr = Unbuffered(sys.stderr)


###############################################################################
#                            logging / status helpers                         #
###############################################################################

def log_info(message):
    print(datetime.now(), f"#### {message}")
    logging.info(message)


def log_warning(message):
    print(datetime.now(), f"#### WARNING: {message}", file=sys.stderr)
    logging.warning(message)


def log_error(message):
    print(datetime.now(), f"#### ERROR: {message}", file=sys.stderr)
    logging.error(message)


def configure_logging(log_to_file=False, log_file="ahlh.workflow.log"):
    formatter = logging.Formatter("%(asctime)s [%(levelname)s] %(message)s")
    stdout_handler = logging.StreamHandler(sys.stdout)
    stdout_handler.setLevel(logging.INFO)
    stdout_handler.setFormatter(formatter)
    stderr_handler = logging.StreamHandler(sys.stderr)
    stderr_handler.setLevel(logging.ERROR)
    stderr_handler.setFormatter(formatter)
    handlers = [stdout_handler, stderr_handler]
    if log_to_file:
        file_handler = logging.FileHandler(log_file, mode="a")
        file_handler.setLevel(logging.INFO)
        file_handler.setFormatter(formatter)
        handlers.append(file_handler)
    logging.basicConfig(level=logging.INFO, handlers=handlers)
    logging.getLogger().setLevel(logging.INFO)


class FileLock:
    """flock-based file lock for safe concurrent status writes."""

    def __init__(self, lockfile, timeout=None):
        self.lockfile = lockfile
        self.timeout = None if timeout is None else float(timeout)
        os.makedirs(os.path.dirname(lockfile) or ".", exist_ok=True)
        self._fd = None

    def _try_lock(self, blocking=True):
        if fcntl is not None:
            flags = fcntl.LOCK_EX if blocking else (fcntl.LOCK_EX | fcntl.LOCK_NB)
            fcntl.flock(self._fd.fileno(), flags)
        else:
            # msvcrt.locking locks a byte from the current file position.
            # Keep the lock file at least one byte long and lock byte 0.
            self._fd.seek(0)
            if self._fd.tell() == 0 and os.path.getsize(self.lockfile) == 0:
                self._fd.write("0")
                self._fd.flush()
            self._fd.seek(0)
            mode = msvcrt.LK_LOCK if blocking else msvcrt.LK_NBLCK
            msvcrt.locking(self._fd.fileno(), mode, 1)

    def __enter__(self):
        self._fd = open(self.lockfile, "a+")
        if self.timeout is None:
            self._try_lock(True)
        else:
            end_time = time.time() + self.timeout
            while time.time() < end_time:
                try:
                    self._try_lock(False)
                    break
                except (BlockingIOError, OSError):
                    time.sleep(0.1)
            else:
                self._fd.close()
                self._fd = None
                raise TimeoutError(f"Timeout acquiring lock: {self.lockfile}")
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        if self._fd is not None:
            try:
                if fcntl is not None:
                    fcntl.flock(self._fd.fileno(), fcntl.LOCK_UN)
                else:
                    self._fd.seek(0)
                    msvcrt.locking(self._fd.fileno(), msvcrt.LK_UNLCK, 1)
            except Exception:
                pass
            try:
                self._fd.close()
            except Exception:
                pass
        self._fd = None


def save_status(status):
    with FileLock(STATUS_LOCK, timeout=10.0):
        with open(STATUS_FILE, "w") as f:
            json.dump(status, f, indent=4)


def load_status():
    with FileLock(STATUS_LOCK, timeout=10.0):
        if os.path.exists(STATUS_FILE):
            with open(STATUS_FILE) as f:
                try:
                    return json.load(f)
                except json.JSONDecodeError:
                    return {}
    return {}


def done(output_files, force=False):
    """Return True if all output files exist and are non-empty. force -> False."""
    if force:
        return False
    if isinstance(output_files, str):
        output_files = [output_files]
    for f in output_files:
        if not os.path.exists(f):
            return False
        if os.path.isfile(f) and os.path.getsize(f) == 0:
            return False
    return True


###############################################################################
#                          conda environment / commands                       #
###############################################################################

def get_conda_env_path(env_name="base"):
    """Resolve exact environment names without requiring conda on PATH."""
    return eval_conda_prefix(env_name)


def prepare_environment(activate_env):
    """Select executable paths without sourcing a potentially stale conda.sh.

    Relocated Conda installs may keep the OLD root inside conda.sh and
    bin/conda. The parent Python process was already started from the desired
    environment; child commands need its bin/ first in PATH. This intentionally
    does not run activation hooks; tools needing them must be verified on the
    destination cluster (or the environment must be reinstalled there).
    """
    if not activate_env:
        return ""
    activate_env_abs = (os.path.realpath(activate_env) if os.path.isabs(activate_env)
                        else get_conda_env_path(activate_env))
    bin_dir = os.path.join(activate_env_abs, "bin")
    if not os.path.isdir(bin_dir):
        raise ValueError(f"Conda environment bin directory not found: {bin_dir}")
    env_name = os.path.basename(activate_env_abs)
    return (f"export PATH={q(bin_dir)}:\"$PATH\" "
            f"CONDA_PREFIX={q(activate_env_abs)} "
            f"CONDA_DEFAULT_ENV={q(env_name)}; ")


def run_command(command, activate_env=None, cwd=None, check=True, stdout_log=None):
    """Run a shell command with streaming output."""
    full_command = f"set -o pipefail; {prepare_environment(activate_env)}{command}"
    print(f"{datetime.now()} #### Running command: {full_command}")
    logging.info(f"Running command: {full_command}")

    log_fh = open(stdout_log, "a") if stdout_log else None
    process = subprocess.Popen(
        full_command, shell=True, executable="/bin/bash", cwd=cwd,
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
        bufsize=1, universal_newlines=True)
    # Only the tail is kept: juicer/hifiasm can emit millions of lines and
    # buffering them all would blow up memory.
    collected = collections.deque(maxlen=200)
    try:
        for line in process.stdout:
            line = line.rstrip("\n")
            print(line)
            collected.append(line)
            if log_fh:
                log_fh.write(line + "\n")
        process.stdout.close()
        returncode = process.wait()
    finally:
        if log_fh:
            log_fh.close()

    if returncode != 0:
        msg = "\n".join(collected)
        if check:
            raise RuntimeError(
                f"{datetime.now()} #### ERROR: Command failed (exit {returncode}): "
                f"{full_command}\n{msg}")
        log_warning(f"Command failed (exit {returncode}) but ignored: {full_command}")
    return "\n".join(collected)


def which_in_env(tool, activate_env=None):
    out = subprocess.run(
        f"{prepare_environment(activate_env)}which {tool}",
        shell=True, executable="/bin/bash",
        stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    path = out.stdout.strip()
    return path if out.returncode == 0 and path else ""


def check_dependencies(module_name, activate_env=None, soft=False):
    print(datetime.now(),
          f"#### Checking dependencies of module '{module_name}' "
          f"in conda environment "
          f"'{activate_env or os.environ.get('CONDA_PREFIX', 'current')}'")
    missing = []
    for tool in DEPENDENCIES.get(module_name, []):
        path = which_in_env(tool, activate_env)
        if path:
            print(f"    [OK]      {tool:<12s} {path}")
        else:
            print(f"    [MISSING] {tool}")
            missing.append(tool)
    if missing:
        if soft:
            log_warning(f"Missing dependencies for '{module_name}': {', '.join(missing)}")
        else:
            log_error(f"Missing dependencies for '{module_name}': {', '.join(missing)}")
        return False, missing
    print(datetime.now(), f"#### All dependencies of '{module_name}' are installed.")
    return True, missing


def check_file_exists(filename, description="File"):
    if os.path.exists(filename):
        return os.path.abspath(filename)
    matching = glob.glob(filename)
    if matching:
        return os.path.abspath(matching[0])
    print(datetime.now(),
          f"#### ERROR: {description} ,'{filename}' not found. Please check.",
          file=sys.stderr)
    raise FileNotFoundError(f"{description} '{filename}' not found. Please check.")


def check_files_existence(file_list, description="File"):
    return [check_file_exists(f, description) for f in file_list]


###############################################################################
#                          contig name sanitization                           #
###############################################################################

# juicer_tools mangles contig names containing '+' or '|' or '/'.
# Ragtag produces names like 'h1tg000003l_1_1_11486660_+' where the trailing
# '+' indicates strand. If left as-is, the .hic internal name differs from
# the .assembly name, and 3d-dna reports "Assembly file does not match cprops
# file". The fix is to normalize names BEFORE they reach juicer:
#     '+' and '-' are preserved verbatim (required by the AHLH workflow)
#     '|', '/', ':', ';', ',', whitespace -> '_'
_UNSAFE_CHARS_RE = re.compile(r"[|/:;,\s]")


def sanitize_contig_name(name):
    """Make a contig name safe for juicer_tools / 3d-dna."""
    if not name:
        return name
    # Do not rewrite trailing '+' or '-' identifiers. In particular, the
    # historical v1.2 '+' -> '_p' conversion is intentionally removed.
    name = _UNSAFE_CHARS_RE.sub("_", name)
    return name


def sanitize_fasta_names(in_fa, out_fa):
    """Copy a FASTA, sanitizing sequence names."""
    n = 0
    with open(in_fa) as fi, open(out_fa, "w") as fo:
        for line in fi:
            if line.startswith(">"):
                head = line[1:].rstrip("\n")
                parts = head.split(None, 1)
                new_name = sanitize_contig_name(parts[0])
                rest = (" " + parts[1]) if len(parts) > 1 else ""
                fo.write(f">{new_name}{rest}\n")
                n += 1
            else:
                fo.write(line)
    return n


def sanitize_agp_component_ids(agp_in, agp_out):
    """Copy an AGP, sanitizing component_id (columns 6) for W/D/F/P/O rows."""
    n = 0
    with open(agp_in) as fi, open(agp_out, "w") as fo:
        for line in fi:
            if not line.strip() or line.startswith("#"):
                fo.write(line)
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 8:
                f = line.split()
            if len(f) < 8:
                fo.write(line)
                continue
            if f[4] in ("W", "D", "F", "P", "O"):
                f[5] = sanitize_contig_name(f[5])
                n += 1
            fo.write("\t".join(f) + "\n")
    return n


def fasta_has_unsafe_names(path):
    """Return True if any sequence name in the FASTA needs sanitization."""
    if not os.path.exists(path):
        return False
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                name = line[1:].split()[0]
                if name.endswith("+") or name.endswith("-") or _UNSAFE_CHARS_RE.search(name):
                    return True
    return False


###############################################################################
#                   FASTA / BED / AGP / PAF / ASSEMBLY parsing                #
###############################################################################

COMPLEMENT = str.maketrans("ACGTNacgtnRYKMrykmBVDHbvdh",
                           "TGCANtgcanYRMKyrmkVBHDvbhd")


def reverse_complement(seq):
    return seq.translate(COMPLEMENT)[::-1]


def write_fasta(fh, name, seq, width=80):
    fh.write(f">{name}\n")
    for i in range(0, len(seq), width):
        fh.write(seq[i:i + width] + "\n")


def open_maybe_gzip(path, mode="rt"):
    if path.endswith(".gz"):
        return gzip.open(path, mode)
    return open(path, mode)


class FastaIndex:
    """Lightweight FASTA index with random access by 0-based half-open interval."""

    class Record:
        __slots__ = ("name", "length", "offset", "linebases", "linewidth")

        def __init__(self, name, length, offset, linebases, linewidth):
            self.name = name
            self.length = length
            self.offset = offset
            self.linebases = linebases
            self.linewidth = linewidth

    def __init__(self, fasta):
        self.fasta = fasta
        self.fai = fasta + ".fai"
        self.records = {}
        self.order = []
        if os.path.exists(self.fai) and os.path.getmtime(self.fai) >= os.path.getmtime(fasta):
            self._read_fai()
        else:
            self._build_fai()
            self._write_fai()

    def _read_fai(self):
        with open(self.fai) as fh:
            for line in fh:
                if not line.strip():
                    continue
                name, length, offset, linebases, linewidth = line.rstrip("\n").split("\t")[:5]
                self.records[name] = self.Record(
                    name, int(length), int(offset), int(linebases), int(linewidth))
                self.order.append(name)

    def _build_fai(self):
        records, order = {}, []
        with open(self.fasta, "rb") as fh:
            line = fh.readline()
            name = None
            seq_start = None
            length = linebases = linewidth = 0
            while line:
                if line.startswith(b">"):
                    if name is not None:
                        records[name] = self.Record(name, length, seq_start, linebases, linewidth)
                    name = line[1:].rstrip(b"\r\n").split()[0].decode()
                    order.append(name)
                    seq_start = fh.tell()
                    length = linebases = linewidth = 0
                else:
                    raw = line.rstrip(b"\r\n")
                    if linebases == 0:
                        linebases = len(raw)
                        linewidth = len(line)
                    length += len(raw)
                line = fh.readline()
            if name is not None:
                records[name] = self.Record(name, length, seq_start, linebases, linewidth)
        self.records = records
        self.order = order

    def _write_fai(self):
        with open(self.fai, "w") as out:
            for name in self.order or list(self.records.keys()):
                r = self.records[name]
                out.write(f"{r.name}\t{r.length}\t{r.offset}\t{r.linebases}\t{r.linewidth}\n")

    def names(self):
        return list(self.order) if self.order else list(self.records.keys())

    def length(self, name):
        return self.records[name].length

    def __contains__(self, name):
        return name in self.records

    def fetch(self, name, start=0, end=None):
        rec = self.records[name]
        if end is None:
            end = rec.length
        start = max(0, int(start))
        end = min(rec.length, int(end))
        if end <= start:
            return ""
        lb, lw = rec.linebases, rec.linewidth
        if lb <= 0:
            lb, lw = rec.length, rec.length + 1

        def filepos(p):
            return rec.offset + (p // lb) * lw + (p % lb)

        chunks, remaining = [], end - start
        with open(self.fasta, "rb") as fh:
            fh.seek(filepos(start))
            while remaining > 0:
                line = fh.readline()
                if not line:
                    break
                part = line.rstrip(b"\r\n")
                take = min(remaining, len(part))
                chunks.append(part[:take])
                remaining -= take
        return b"".join(chunks).decode()


def read_bed(path):
    records = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith(("#", "track", "browser")):
                continue
            f = line.split()
            if len(f) < 3:
                continue
            records.append((f[0], int(f[1]), int(f[2]), f[3] if len(f) >= 4 else ""))
    return records


def read_agp(path):
    rows = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            f = line.split("\t")
            if len(f) < 8:
                f = line.split()
            if len(f) < 8:
                continue
            row = {
                "object": f[0], "object_beg": int(f[1]), "object_end": int(f[2]),
                "part_number": int(f[3]), "component_type": f[4],
            }
            if f[4] in ("W", "D", "F", "P", "O"):
                row["component_id"] = f[5]
                row["component_beg"] = int(f[6])
                row["component_end"] = int(f[7])
                row["orientation"] = f[8] if len(f) > 8 else "+"
            else:
                row["gap_length"] = int(f[5])
                row["gap_type"] = f[6] if len(f) > 6 else "scaffold"
                row["linkage"] = f[7] if len(f) > 7 else "yes"
            rows.append(row)
    return rows


def write_agp(path, rows):
    with open(path, "w") as out:
        for r in rows:
            if r["component_type"] in ("W", "D", "F", "P", "O"):
                out.write("\t".join([
                    r["object"], str(r["object_beg"]), str(r["object_end"]),
                    str(r["part_number"]), r["component_type"], r["component_id"],
                    str(r["component_beg"]), str(r["component_end"]),
                    r.get("orientation", "+")]) + "\n")
            else:
                out.write("\t".join([
                    r["object"], str(r["object_beg"]), str(r["object_end"]),
                    str(r["part_number"]), r["component_type"], str(r["gap_length"]),
                    r.get("gap_type", "scaffold"), r.get("linkage", "yes")]) + "\n")


def read_paf(path):
    records = []
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            records.append({
                "query": f[0], "query_len": int(f[1]), "q_start": int(f[2]), "q_end": int(f[3]),
                "strand": f[4], "target": f[5], "target_len": int(f[6]),
                "t_start": int(f[7]), "t_end": int(f[8]),
                "nmatch": int(f[9]), "aln_len": int(f[10]), "mapq": int(f[11]),
            })
    return records


def read_assembly(path):
    """
    Parse a Juicebox / 3d-dna ".assembly" file.

    Canonical format (JBAT, aidenlab):
        part 1 - one line per input contig/scaffold, starting with '>':
                     >contigName  index  length        (index starts at 1)
        part 2 - one line per group (scaffold / chromosome):
                     idx1 idx2 -idx3 ...               (negative == reverse)

    Returns (contigs, groups) where
        contigs = [(name, index, length), ...]
        groups  = [[signed_index, ...], ...]
    """
    contigs, groups = [], []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                f = line[1:].split()
                if len(f) < 3:
                    log_warning(f"read_assembly: malformed header line in {path}: "
                                f"'{line}' (expected '>name index length')")
                    continue
                try:
                    contigs.append((f[0], int(f[1]), int(f[2])))
                except ValueError:
                    log_warning(f"read_assembly: non-numeric index/length in {path}: '{line}'")
            else:
                try:
                    groups.append([int(x) for x in line.split()])
                except ValueError:
                    log_warning(f"read_assembly: non-numeric group line in {path}: '{line}'")
    return contigs, groups


def write_assembly(path, contigs, groups):
    """
    Write a Juicebox / 3d-dna ".assembly" file (see read_assembly).

    contigs = [(name, index, length), ...]   index is 1-based
    groups  = [[signed_index, ...], ...]     one line per scaffold
    """
    with open(path, "w") as out:
        for name, index, length in contigs:
            out.write(f">{name} {index} {length}\n")
        for g in groups:
            out.write(" ".join(str(x) for x in g) + "\n")
    return path


def validate_assembly(path, require_index_continuity=True):
    """
    Check that a .assembly file follows the Juicebox / 3d-dna convention
    ('>name index length' headers + lines of signed indices).

    3d-dna's lift-input-mnd-to-asm-mnd.awk aborts with
    "Assembly file does not match cprops file. Exiting!" as soon as one field
    of a group line is not a key of its cprops table, i.e. whenever the header
    lines do not carry "index length".

    Returns (ok, message).
    """
    if not os.path.exists(path):
        return False, f"{path} does not exist"
    if os.path.getsize(path) == 0:
        return False, f"{path} is empty"
    contigs, groups = read_assembly(path)
    if not contigs:
        return False, (f"{path}: no '>name index length' header lines found; "
                       f"3d-dna needs the cprops-style header block")
    indices = {i for _n, i, _l in contigs}
    if len(indices) != len(contigs):
        return False, f"{path}: duplicated contig indices ({len(contigs)} entries, {len(indices)} unique)"
    names = [n for n, _i, _l in contigs]
    if len(set(names)) != len(names):
        return False, f"{path}: duplicated contig names"
    if require_index_continuity and sorted(indices) != list(range(1, len(contigs) + 1)):
        return False, (f"{path}: indices are not 1..N (got {len(indices)} indices, "
                       f"min={min(indices)}, max={max(indices)})")
    bad = [x for g in groups for x in g if abs(x) not in indices]
    if bad:
        return False, (f"{path}: {len(bad)} group entries reference unknown indices "
                       f"(e.g. {bad[:5]})")
    if not groups:
        return False, f"{path}: no group (scaffold) lines"
    covered = {abs(x) for g in groups for x in g}
    uncovered = len(indices) - len(covered)
    return True, (f"{path}: OK - {len(contigs)} contigs, {len(groups)} groups, "
                  f"{uncovered} contig(s) not placed in any group")


###############################################################################
#           Python re-implementations of small shell-script utilities         #
###############################################################################

def gfa_to_fasta(gfa, fasta):
    n = 0
    with open_maybe_gzip(gfa, "rt") as fin, open(fasta, "w") as out:
        for line in fin:
            if not line.startswith("S\t"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                continue
            out.write(f">{f[1]}\n{f[2]}\n")
            n += 1
    if n == 0:
        raise RuntimeError(f"No S-lines found in {gfa}. Please check the GFA file.")
    log_info(f"gfa_to_fasta: {n} sequences written to {fasta}")
    return fasta


def write_whole_genome_bed(index_fai, bed_out):
    index = FastaIndex(index_fai.replace(".fai", ""))
    with open(bed_out, "w") as out:
        for name in index.names():
            out.write(f"{name}\t0\t{index.length(name)}\n")
    log_info(f"write_whole_genome_bed: {len(index.names())} contigs -> {bed_out}")
    return bed_out


def write_annotations_json(bed_abs_path, annotation_name, json_out):
    payload = {annotation_name: os.path.abspath(bed_abs_path)}
    with open(json_out, "w") as out:
        json.dump(payload, out, indent=4)
    log_info(f"write_annotations_json: {json_out} -> {payload}")
    return json_out


def agp_to_groups(agp, label=None, sanitize=True):
    """
    Read a ragtag (or any) AGP and return the ordered groups:
        [(group_name, [(component_id, orientation), ...]), ...]

    sanitize : bool
        Rewrite component ids via sanitize_contig_name() so that they match a
        FASTA whose names were also sanitized.  AHLH 2.0 defaults to False
        (keep ragtag's own ids verbatim) because ragtag scaffold copies the
        component id straight out of the input FASTA, so the AGP and the FASTA
        already agree.  Sanitizing only one of the two is what makes the
        Juicebox boxes drift away from the heat map.
    """
    rows = read_agp(agp)
    groups, order = [], []
    for r in rows:
        if r["component_type"] not in ("W", "D", "F", "P", "O"):
            continue
        gname = r["object"]
        if gname not in order:
            order.append(gname)
            groups.append((gname, []))
        idx = order.index(gname)
        cid = r["component_id"]
        if sanitize:
            cid = sanitize_contig_name(cid)
        groups[idx][1].append((cid, r.get("orientation", "+")))
    log_info(f"agp_to_groups{'(' + label + ')' if label else ''}: "
             f"{len(groups)} groups / {sum(len(g[1]) for g in groups)} components "
             f"from {agp}")
    return groups


def build_assembly_from_agps(agp_specs, fasta, out_assembly,
                             group_table_out=None, strict=True,
                             interleave=True, sanitize=False):
    """
    Build the Juicebox / 3d-dna ".assembly" file consumed by
    run-assembly-visualizer.sh.

    Format (this is the format 3d-dna's lift-input-mnd-to-asm-mnd.awk expects;
    writing "name start end strand" lines instead triggers
    "Assembly file does not match cprops file. Exiting!"):
        >contigName index length        # one line per sequence of `fasta`
        idx1 idx2 -idx3                 # one line per group (scaffold)

    Parameters
    ----------
    agp_specs : [(label, agp_path), ...]
        One entry per haplotype, e.g. [("hap1", agp1), ("hap2", agp2)].
        Indices are assigned globally using the FASTA order; the group lines
        (not the header indices) set the displayed scaffold order.
    fasta : str
        The very FASTA the Hi-C reads were aligned to (hap1 + hap2, names
        preserved verbatim). Contig order/length are taken from here; the
        header block's order may be hap1-then-hap2, while the scaffold group
        lines below are interleaved to set the actual Juicebox layout.
    group_table_out : str or None
        Optional side-car TSV listing group -> contigs (for bookkeeping).
    strict : bool
        Raise if an AGP references a contig that is absent from `fasta`.
    """
    index = FastaIndex(fasta)
    names = index.names()
    if not names:
        raise RuntimeError(f"build_assembly_from_agps: no sequences found in {fasta}")
    if len(set(names)) != len(names):
        dup = sorted({n for n in names if names.count(n) > 1})
        raise RuntimeError(
            f"build_assembly_from_agps: duplicated sequence names in {fasta}: "
            f"{dup[:5]} ... Juicer/3d-dna require unique contig names.")

    index_of = {n: (i + 1) for i, n in enumerate(names)}
    length_of = {n: index.length(n) for n in names}

    contigs = [(n, index_of[n], length_of[n]) for n in names]

    groups_idx, group_rows, placed, missing, dup_seen = [], [], set(), [], []

    # ---- collect the groups of every haplotype, keeping AGP order ---------- #
    per_hap = [(label, agp_to_groups(agp, label, sanitize=sanitize))
               for label, agp in agp_specs]

    # Interleave by reference scaffold name rather than list position: if one
    # haplotype lacks a chromosome, positional pairing would shift all later
    # chromosomes. RagTag uses the same reference for both haplotypes.
    if interleave and len(per_hap) >= 2:
        order = []
        tables = []
        for label, groups in per_hap:
            table = {}
            for group in groups:
                gname = group[0]
                if gname in table:
                    raise ValueError(f"Duplicate AGP scaffold {gname!r} in {label}")
                table[gname] = group
                if gname not in order:
                    order.append(gname)
            tables.append((label, table))
        ordered = [(label, table[gname]) for gname in order
                   for label, table in tables if gname in table]
        log_info(f"build_assembly_from_agps: interleaving by reference scaffold "
                 f"name ({', '.join(f'{l}={len(g)}' for l, g in per_hap)}) "
                 f"-> {len(ordered)} scaffold lines")
    else:
        ordered = [(label, g) for label, gs in per_hap for g in gs]

    for label, (gname, items) in ordered:
        line, seen_here = [], set()
        for cname, orient in items:
            if cname not in index_of:
                missing.append((label, gname, cname))
                continue
            i = index_of[cname]
            if i in placed:
                dup_seen.append((label, gname, cname))
                continue
            if i in seen_here:
                dup_seen.append((label, gname, cname))
                continue
            seen_here.add(i)
            placed.add(i)
            line.append(-i if orient == "-" else i)
        if not line:
            continue
        groups_idx.append(line)
        group_rows.append((f"{gname}|{label}", gname, label,
                           " ".join(f"{'-' if x < 0 else ''}{names[abs(x) - 1]}"
                                    for x in line)))

    unplaced = [i for i in range(1, len(names) + 1) if i not in placed]
    for i in unplaced:               # keep them visible / editable in Juicebox
        groups_idx.append([i])

    if missing:
        msg = (f"build_assembly_from_agps: {len(missing)} AGP components are absent "
               f"from {fasta} (e.g. {missing[:3]}). This usually means the AGP and "
               f"the FASTA fed to juicer disagree on contig names.")
        if strict:
            raise RuntimeError(msg)
        log_warning(msg)
    if dup_seen:
        log_warning(f"build_assembly_from_agps: {len(dup_seen)} contigs appear in more "
                    f"than one group (e.g. {dup_seen[:3]}); only the first "
                    f"occurrence was kept.")

    write_assembly(out_assembly, contigs, groups_idx)
    total = sum(length_of.values())
    scale = 1 + int(total / 2100000000)
    log_info(f"build_assembly_from_agps: {len(contigs)} contigs, "
             f"{len(group_rows)} groups from AGP, {len(unplaced)} unplaced contig(s) "
             f"-> {out_assembly}")
    log_info(f"build_assembly_from_agps: total length = {total} bp")
    if scale > 1:
        # 3d-dna 只为 >2.1 Gb 的组装做压缩；它把 awk 重映射的坐标和 pre 收到
        # 的基因组长度都除以同一个 scale，所以 .hic 内部是自洽的，Juicebox
        # 打开时会自动把 .assembly 缩放到同一坐标系。
        # 手工在 'Assembly -> Set Scale' 里再填一次会造成二次缩放 —— 那是
        # 蓝色方框与红色区块错位的另一个常见来源，所以这里明确劝阻。
        log_warning(f"build_assembly_from_agps: assembly is {total} bp (>2.1 Gb); "
                    f"3d-dna will internally down-scale by ~{scale}x. "
                    f"Do NOT set 'Assembly -> Set Scale' manually in Juicebox - "
                    f"it auto-detects this and setting it again shifts the blue "
                    f"contig boxes away from the red contact blocks.")
    else:
        log_info(f"build_assembly_from_agps: total <= 2.1 Gb, 3d-dna will use "
                 f"scale 1 (no down-scaling, no Set Scale needed).")

    if group_table_out:
        with open(group_table_out, "w") as out:
            out.write("group\tsource_object\thaplotype\tcontigs\n")
            for row in group_rows:
                out.write("\t".join(row) + "\n")
        log_info(f"build_assembly_from_agps: group table -> {group_table_out}")

    return {
        "assembly": out_assembly,
        "n_contigs": len(contigs),
        "n_groups": len(group_rows),
        "n_unplaced": len(unplaced),
        "total_length": total,
        "scale": scale,
        "missing": missing,
        "duplicated": dup_seen,
    }


def mock_agp_file(fasta, agp_out):
    index = FastaIndex(fasta)
    rows = []
    for name in index.names():
        length = index.length(name)
        rows.append({
            "object": name, "object_beg": 1, "object_end": length, "part_number": 1,
            "component_type": "W", "component_id": name, "component_beg": 1,
            "component_end": length, "orientation": "+",
        })
    write_agp(agp_out, rows)
    log_info(f"mock_agp_file: {len(rows)} sequences -> {agp_out}")
    return agp_out


def extract_collapsed_sequences(hap1_fasta, hap2_fasta, flagger_bed, min_len,
                                hap1_col_out, hap2_col_out, mode="missing"):
    idx1 = FastaIndex(hap1_fasta)
    idx2 = FastaIndex(hap2_fasta)
    records = read_bed(flagger_bed)

    collapsed = [(c, s, e) for c, s, e, lab in records
                 if lab.strip().lower() == "col" and (e - s) >= min_len]
    collapsed.sort(key=lambda x: (x[0], x[1]))
    log_info(f"extract_collapsed_sequences: {len(collapsed)} segments >= {min_len} bp "
             f"(of {len(records)} flagger records)")

    if not collapsed:
        open(hap1_col_out, "w").close()
        open(hap2_col_out, "w").close()
        return hap1_col_out, hap2_col_out, 0

    merged = []
    for chrom, start, end in collapsed:
        if merged and merged[-1][0] == chrom and start <= merged[-1][2]:
            merged[-1] = (chrom, merged[-1][1], max(merged[-1][2], end))
        else:
            merged.append((chrom, start, end))

    stat = {"hap1": 0, "hap2": 0, "unknown": 0, "bp": 0}
    used1, used2 = set(idx1.names()), set(idx2.names())
    with open(hap1_col_out, "w") as o1, open(hap2_col_out, "w") as o2:
        def add_fragment(out, hap, original_name, seq, used):
            # In --collapse_mode both, the two FASTAs are later concatenated.
            # Give rescued fragments unique per-haplotype IDs, while leaving
            # every pre-existing contig ID (including '+' and '-') unchanged.
            new_name = f"{hap}__{original_name}"
            if new_name in used:
                raise RuntimeError(f"Collapsed rescue ID collision: {new_name}")
            used.add(new_name)
            write_fasta(out, new_name, seq)

        for chrom, start, end in merged:
            in_hap1 = chrom in idx1
            in_hap2 = chrom in idx2
            if not in_hap1 and not in_hap2:
                stat["unknown"] += 1
                log_warning(f"collapsed segment {chrom}:{start}-{end} not found, skipped")
                continue
            seq = idx1.fetch(chrom, start, end) if in_hap1 else idx2.fetch(chrom, start, end)
            if len(seq) != end - start:
                raise RuntimeError(f"Collapsed BED interval outside FASTA bounds: {chrom}:{start}-{end}; "
                                   f"fetched {len(seq)} bp")
            name = f"{chrom}_col_{start + 1}_{end}"
            stat["bp"] += len(seq)
            if mode == "both":
                add_fragment(o1, 'hap1', name, seq, used1)
                add_fragment(o2, 'hap2', name, seq, used2)
                stat["hap1"] += 1
                stat["hap2"] += 1
            elif mode == "self":
                if in_hap1:
                    add_fragment(o1, 'hap1', name, seq, used1)
                    stat["hap1"] += 1
                else:
                    add_fragment(o2, 'hap2', name, seq, used2)
                    stat["hap2"] += 1
            else:
                if in_hap1 and not in_hap2:
                    add_fragment(o2, 'hap2', name, seq, used2)
                    stat["hap2"] += 1
                elif in_hap2 and not in_hap1:
                    add_fragment(o1, 'hap1', name, seq, used1)
                    stat["hap1"] += 1
                else:
                    raise RuntimeError(f"Collapsed segment {chrom}:{start}-{end} occurs in both "
                                       "haplotype FASTAs; cannot determine a missing recipient. "
                                       "Inspect duplicated contig IDs before resuming.")
    if stat['unknown']:
        raise RuntimeError(f"Flagger BED contains {stat['unknown']} collapsed intervals on "
                           "unknown contigs; check BED and purged FASTA versions. "
                           "Not continuing with an incomplete rescue.")
    log_info(f"extract_collapsed_sequences: added {stat['hap1']} to hap1, "
             f"{stat['hap2']} to hap2, total {stat['bp']} bp "
             f"({stat['unknown']} skipped)")
    return hap1_col_out, hap2_col_out, stat["bp"]


def concatenate_fastas(inputs, out):
    with open(out, "w") as o:
        for fa in inputs:
            with open_maybe_gzip(fa, "rt") as fh:
                for line in fh:
                    o.write(line)
    log_info(f"concatenate_fastas: {' + '.join(inputs)} -> {out}")
    return out


def target_to_number(target, nchr=None):
    """
    Extract the chromosome number from a reference sequence name.

    Handles 'chr01' / 'chr1' / 'SL4.0ch01' / 'Chr02' / 'chromosome_12'.
    The trailing number is preferred ('SL4.0ch01' -> 1, not 4); if that number
    cannot be a chromosome number, the first number of the name is used.
    """
    base = os.path.basename(str(target))
    m = re.search(r"(\d+)\D*$", base) or re.search(r"(\d+)", base)
    if not m:
        return None
    num = int(m.group(1))
    if nchr and num > nchr:
        m2 = re.search(r"(\d+)", base)
        if m2 and int(m2.group(1)) <= nchr:
            num = int(m2.group(1))
    return num


def calc_chr_name_strand(paf, ploidy, nchr, min_align_len, out_xls,
                         chr_prefix="chr", chr_width=2):
    records = read_paf(paf)
    filtered = [r for r in records if (r["q_end"] - r["q_start"]) >= min_align_len]
    log_info(f"calc_chr_name_strand: {len(filtered)} / {len(records)} alignments "
             f">= {min_align_len} bp")

    best = {}
    for r in filtered:
        aln = r["q_end"] - r["q_start"]
        if r["query"] not in best or aln > (best[r["query"]]["q_end"] - best[r["query"]]["q_start"]):
            best[r["query"]] = r

    by_target = {}
    for query, rec in best.items():
        by_target.setdefault(rec["target"], []).append(
            (query, rec["q_end"] - rec["q_start"], rec["strand"]))

    def target_to_number(tname):
        # Prefer the terminal chromosome number: SL4.0ch01 -> 1,
        # chromosome_12 -> 12.  Falling back to the first number preserves
        # support for simple names such as chr1.
        return globals()["target_to_number"](tname, nchr)

    corres = []
    for target, items in by_target.items():
        num = target_to_number(target)
        if num is None or num > nchr or num < 1:
            log_warning(f"calc_chr_name_strand: cannot derive a chromosome "
                        f"number within 1..{nchr} from '{target}', skipped")
            continue
        items.sort(key=lambda x: x[1], reverse=True)
        name = target if not chr_prefix else f"{chr_prefix}{num:0{chr_width}d}"
        for query, _aln_len, strand in items[:ploidy]:
            corres.append((query, name, strand))
    if len(corres) != ploidy * nchr:
        raise RuntimeError(
            f"Chromosome assignment incomplete: {len(corres)}/{ploidy * nchr} "
            f"scaffolds assigned (min_align_len={min_align_len}). Inspect {paf} "
            "and reduce --min_align_len only if the alignments support it.")
    counts = collections.Counter(name for _query, name, _strand in corres)
    expected_names = {f"{chr_prefix}{i:0{chr_width}d}" for i in range(1, nchr + 1)} if chr_prefix else {
        target for target in by_target if 1 <= (target_to_number(target) or 0) <= nchr}
    if set(counts) != expected_names or any(counts[name] != ploidy for name in expected_names):
        raise RuntimeError(
            f"Chromosome assignment is not {ploidy} scaffolds for each of "
            f"{nchr} chromosomes. Counts: {dict(sorted(counts.items()))}. "
            f"Check reference IDs and {paf}; do not rely only on the total {len(corres)}.")
    corres.sort(key=lambda x: x[1])
    temporary = out_xls + '.tmp'
    with open(temporary, 'w') as out:
        for query, name, strand in corres:
            out.write(f'{query}\t{name}\t{strand}\n')
    os.replace(temporary, out_xls)
    log_info(f"calc_chr_name_strand: {len(corres)} scaffolds assigned to {nchr} "
             f"chromosomes (ploidy = {ploidy}) -> {out_xls}")
    return out_xls


def rename_scaf_strand(corres_xls, fasta, out_fasta, hap_suffix="_H"):
    corres = {}
    with open(corres_xls) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                f = line.split()
            if len(f) < 3:
                continue
            corres[f[0]] = (f[1], f[2])

    index = FastaIndex(fasta)
    n_renamed = n_flipped = n_un = 0

    # How many scaffolds map to each chromosome? Only when a chromosome is hit
    # more than once do we need the _H1/_H2 suffix (ploidy > 1).
    wanted = {}
    for name in index.names():
        if name in corres:
            wanted[corres[name][0]] = wanted.get(corres[name][0], 0) + 1

    used = {}
    with open(out_fasta, "w") as out:
        for name in index.names():
            seq = index.fetch(name)
            if name in corres:
                newname, strand = corres[name]
                if wanted.get(newname, 1) > 1:
                    used[newname] = used.get(newname, 0) + 1
                    newname = f"{newname}{hap_suffix}{used[newname]}"
                if strand == "-":
                    seq = reverse_complement(seq)
                    n_flipped += 1
                n_renamed += 1
            else:
                newname = name
                n_un += 1
            write_fasta(out, newname, seq)
    log_info(f"rename_scaf_strand: {n_renamed} renamed ({n_flipped} revcomp), "
             f"{n_un} unanchored -> {out_fasta}")
    return out_fasta


def split_hap12(fasta, hap1_out, hap2_out, hap_suffix="_H"):
    pattern = re.compile(rf"^(.*?){re.escape(hap_suffix)}(\d+)$")
    index = FastaIndex(fasta)
    seen = {}
    counts = {"hap1": 0, "hap2": 0}
    with open(hap1_out, "w") as o1, open(hap2_out, "w") as o2:
        for name in index.names():
            m = pattern.match(name)
            if m:
                base = m.group(1)
                hap = int(m.group(2))
                if hap not in (1, 2):
                    log_warning(f"split_hap12: '{name}' haplotype {hap} (>2), assigned to hap2")
                    hap = 2
            else:
                # Unanchored scaffolds belong in the haplotype-resolved
                # genome, not the chromosome-only FASTAs. Their parental
                # origin cannot be inferred from the name alone.
                continue
            seq = index.fetch(name)
            if hap == 1:
                write_fasta(o1, base, seq)
                counts["hap1"] += 1
            else:
                write_fasta(o2, base, seq)
                counts["hap2"] += 1
    log_info(f"split_hap12: hap1 = {counts['hap1']}, hap2 = {counts['hap2']}")
    return hap1_out, hap2_out


###############################################################################
#                            workflow step helpers                            #
###############################################################################

def safe_step(task_name, func, status, resume, *args, **kwargs):
    """
    Run a pipeline step, record its status, and support --resume.
    When resume is on and the step is already marked Completed, the step is
    re-invoked so the caller can still unpack its return values; each step_*
    function short-circuits via done() when its outputs already exist.
    """
    if resume and status.get(task_name) == "Completed":
        log_info(f"Step '{task_name}' already completed (resume enabled). "
                 f"Re-invoking step to obtain output paths; step will self-skip via done().")
    try:
        result = func(*args, **kwargs)
        status[task_name] = "Completed"
        save_status(status)
        return result
    except Exception as e:
        log_error(f"Step '{task_name}' failed: {e}")
        log_error(f"Stacktrace: {traceback.format_exc()}")
        status[task_name] = "Failed"
        save_status(status)
        raise


def q(path):
    return shlex.quote(str(path))


_SCRIPT_LAUNCHERS = {
    ".py": "python",
    ".pl": "perl",
    ".sh": "bash",
    ".bash": "bash",
    ".r": "Rscript",
    ".R": "Rscript",
}


def wrap_script(path, python="python"):
    
    path_str = str(path)
    is_path_like = (os.path.sep in path_str) or path_str.startswith(".")

    if is_path_like:
        if os.path.isfile(path_str) and os.access(path_str, os.X_OK):
            return shlex.quote(path_str)
        ext = os.path.splitext(path_str)[1]
        interp = _SCRIPT_LAUNCHERS.get(ext) or _SCRIPT_LAUNCHERS.get(ext.lower())
        if interp:
            return f"{interp} {shlex.quote(path_str)}"
        return shlex.quote(path_str)

    # Bare command name: hand it to the shell as-is, so `source activate`
    # has a chance to put it on PATH.
    return shlex.quote(path_str)

def ensure_juicer_tools_jar(options, work_dir, juicer_dir=None, threed_dna_dir=None):
    """
    Copy the jar specified by --juicer_tools_jar to every location where
    juicer.sh / 3d-dna look for it. Returns the list of written paths.
    """
    jar_src = getattr(options, "juicer_tools_jar", None)
    if not jar_src:
        return []
    jar_src = os.path.abspath(jar_src)
    if not os.path.isfile(jar_src):
        log_warning(f"--juicer_tools_jar path does not exist: {jar_src}")
        return []
    targets = [
        os.path.join(work_dir, "scripts", "common", "juicer_tools.jar"),
        os.path.join(work_dir, "juicer_tools.jar"),
        os.path.join(os.getcwd(), "juicer_tools.jar"),
    ]
    if juicer_dir:
        targets.append(os.path.join(juicer_dir, "CPU", "common", "juicer_tools.jar"))
    if threed_dna_dir:
        targets.append(os.path.join(threed_dna_dir, "visualize", "juicer_tools.jar"))
    written = []
    for dst in targets:
        try:
            if os.path.abspath(dst) == jar_src:
                written.append(dst)
                continue
            os.makedirs(os.path.dirname(dst) or ".", exist_ok=True)
            shutil.copyfile(jar_src, dst)
            written.append(dst)
        except Exception as e:
            log_warning(f"Could not copy juicer_tools.jar to {dst}: {e}")
    log_info(f"juicer_tools.jar prepared at: {written}")
    return written


def step_log(options, name, log_root=None):
    root = os.path.abspath(log_root or ".")
    os.makedirs(os.path.join(root, LOG_DIR), exist_ok=True)
    return os.path.join(root, LOG_DIR, f"{options.prefix}.{name}.log")


###############################################################################
#   STAGE I  ahlh_assemble: hifiasm -> purge -> flagger -> ragtag -> hic      #
###############################################################################

def step_hifiasm(options):
    prefix = options.prefix
    env = options.activate_env
    workdir = prefix
    os.makedirs(workdir, exist_ok=True)
    gfa1 = os.path.join(workdir, f"{prefix}.hic.hap1.p_ctg.gfa")
    gfa2 = os.path.join(workdir, f"{prefix}.hic.hap2.p_ctg.gfa")
    if done([gfa1, gfa2], options.force):
        log_info(f"step_hifiasm: outputs exist, skipping.")
        return gfa1, gfa2

    hifi = " ".join(q(f) for f in options.hifi)
    hic1 = ",".join(q(f) for f in options.hic1)
    hic2 = ",".join(q(f) for f in options.hic2)
    cmd = (f"hifiasm -l {options.hifiasm_l} -t {options.threads} "
           f"--h1 {hic1} --h2 {hic2} {hifi} "
           f"-o {q(os.path.join(workdir, prefix))} {options.hifiasm_opts}")
    run_command(cmd, env, stdout_log=step_log(options, "hifiasm"))
    check_files_existence([gfa1, gfa2], "hifiasm GFA")
    return gfa1, gfa2


def step_gfa_to_fasta(options, gfa1, gfa2):
    prefix = options.prefix
    fa1 = os.path.join(prefix, f"{prefix}.hic.hap1.p_ctg.fasta")
    fa2 = os.path.join(prefix, f"{prefix}.hic.hap2.p_ctg.fasta")
    if done([fa1, fa2], options.force):
        log_info(f"step_gfa_to_fasta: outputs exist, skipping.")
        return fa1, fa2
    gfa_to_fasta(gfa1, fa1)
    gfa_to_fasta(gfa2, fa2)
    return fa1, fa2


def step_purge_dups(options, hap, contig_fasta):
    prefix = options.prefix
    env = options.activate_env
    purged = f"{prefix}.hic.{hap}.purged.fasta"
    purged_sub = os.path.join(prefix, purged)

    if done(purged, options.force):
        log_info(f"step_purge_dups ({hap}): {purged} exists, skipping.")
        return purged

    tmpdir = os.path.join(prefix, f"purge_dups_{hap}")
    os.makedirs(tmpdir, exist_ok=True)
    hifi = " ".join(q(f) for f in options.hifi)
    base = os.path.join(tmpdir, f"{prefix}_{hap}")

    run_command(f"minimap2 -t {options.threads} -x map-hifi {q(contig_fasta)} {hifi} "
                f"> {q(base)}_aln.paf", env,
                stdout_log=step_log(options, f"purge_{hap}"))
    run_command(f"pbcstat -O {q(tmpdir)} {q(base)}_aln.paf && "
                f"mv {q(tmpdir)}/PB.base.cov {q(base)}_PB.base.cov && "
                f"mv {q(tmpdir)}/PB.stat {q(base)}_PB.stat", env,
                stdout_log=step_log(options, f"purge_{hap}"))
    run_command(f"calcuts {q(base)}_PB.stat > {q(base)}_cutoffs "
                f"2> {q(base)}_calcults.log", env,
                stdout_log=step_log(options, f"purge_{hap}"))
    run_command(f"split_fa {q(contig_fasta)} > {q(base)}_split.fa", env,
                stdout_log=step_log(options, f"purge_{hap}"))
    run_command(f"minimap2 -xasm5 -DP -t {options.threads} {q(base)}_split.fa "
                f"{q(base)}_split.fa > {q(base)}_split_self_aln.paf", env,
                stdout_log=step_log(options, f"purge_{hap}"))
    run_command(f"purge_dups -f {options.purge_f} {options.purge_dups_opts} "
                f"-T {q(base)}_cutoffs -c {q(base)}_PB.base.cov "
                f"{q(base)}_split_self_aln.paf > {q(base)}_dups.bed", env,
                stdout_log=step_log(options, f"purge_{hap}"))
    run_command(f"get_seqs -e -s -p {q(base)} {q(base)}_dups.bed {q(contig_fasta)}", env,
                stdout_log=step_log(options, f"purge_{hap}"))

    run_command(f"mv {q(base)}.purged.fa {q(purged_sub)}", env)
    if os.path.abspath(purged_sub) != os.path.abspath(purged):
        shutil.copyfile(purged_sub, purged)
    check_file_exists(purged, f"purge_dups output ({hap})")
    return purged


def step_flagger(options, hap1_purged, hap2_purged):
    """
    Flagger: meryl + winnowmap + samtools -> bam2cov -> hmm_flagger ->
    final_flagger_prediction.bed.

    Sub-step breakpoints:
      hap12.fa / .fai / whole_genome.bed / meryl k15 / BAM / cov.gz are each
      checked independently, so --resume will not re-run the expensive
      winnowmap step if its BAM already exists.

    hmm_flagger threads:
      controlled by --flagger_threads (default = --threads); set to a small
      number if hmm_flagger segfaults at high thread counts.
    """
    prefix = options.prefix
    env = options.activate_env
    flagger_dir = f"{prefix}_flagger"
    os.makedirs(flagger_dir, exist_ok=True)
    hap12 = os.path.join(flagger_dir, f"{prefix}.hap12.purged.fa")
    prediction = os.path.join(flagger_dir, "hmm_flagger_outputs",
                              "final_flagger_prediction.bed")

    if done(prediction, options.force):
        log_info(f"step_flagger: {prediction} exists, skipping.")
        return prediction, hap12

    if not done(hap12, options.force):
        concatenate_fastas([hap1_purged, hap2_purged], hap12)
    if not done(hap12 + ".fai", options.force):
        run_command(f"samtools faidx {q(hap12)}", env,
                    stdout_log=step_log(options, "flagger"))
    else:
        log_info(f"step_flagger: {hap12}.fai exists, skip faidx.")

    bed = os.path.join(flagger_dir, f"{prefix}.whole_genome.bed")
    if not done(bed, options.force):
        write_whole_genome_bed(hap12 + ".fai", bed)
    write_annotations_json(os.path.realpath(bed), f"{prefix}.whole_genome",
                           os.path.join(flagger_dir, f"{prefix}.annotations_path.json"))

    meryl_db = os.path.join(flagger_dir, f"{prefix}.hifi.db")
    kmer_list = os.path.join(flagger_dir, f"{prefix}.hifi.k15.txt")
    if not done(kmer_list, options.force):
        meryl_input = (" ".join(q(f) for f in options.hifi)
                       if options.meryl_source == "reads" else q(hap12))
        shutil.rmtree(meryl_db, ignore_errors=True)
        run_command(f"meryl count k={options.kmer} output {q(meryl_db)} {meryl_input}",
                    env, stdout_log=step_log(options, "flagger"))
        run_command(f"meryl print greater-than distinct={options.meryl_distinct} "
                    f"{q(meryl_db)} > {q(kmer_list)}", env,
                    stdout_log=step_log(options, "flagger"))
    else:
        log_info(f"step_flagger: {kmer_list} exists, skip meryl.")

    bam = os.path.join(flagger_dir, f"{prefix}.hifi.bam")
    if not done([bam, bam + ".bai"], options.force):
        hifi_for_map = " ".join(q(f) for f in options.hifi)
        run_command(
            f"winnowmap -W {q(kmer_list)} -ax map-pb -Y -L --eqx --cs -I8g "
            f"-t {options.threads} {q(hap12)} {hifi_for_map} | "
            f"samtools sort -O bam -@ {options.threads} -m 2G > {q(bam)}",
            env, stdout_log=step_log(options, "flagger"))
        run_command(f"samtools index {q(bam)}", env,
                    stdout_log=step_log(options, "flagger"))
    else:
        log_info(f"step_flagger: {bam} exists, skip winnowmap.")

    if not done([bam, bam + '.bai']):
        raise RuntimeError(f"Flagger BAM or BAM index is missing/empty: {bam}")
    run_command(f"samtools quickcheck -v {q(os.path.realpath(bam))}", env,
                stdout_log=step_log(options, "flagger"))

    alpha_tsv_src = None
    if options.alpha_tsv:
        if os.path.isfile(options.alpha_tsv):
            alpha_tsv_src = os.path.abspath(options.alpha_tsv)
        elif os.path.isdir(options.alpha_tsv):
            cand = os.path.join(options.alpha_tsv, "alphaTsv")
            if os.path.isfile(cand):
                alpha_tsv_src = os.path.abspath(cand)
            else:
                log_warning(f"--alpha_tsv is a directory but no 'alphaTsv' inside: "
                            f"{options.alpha_tsv}")
        else:
            log_warning(f"--alpha_tsv path does not exist: {options.alpha_tsv}")
    if alpha_tsv_src is None and os.path.isfile("alphaTsv"):
        alpha_tsv_src = os.path.abspath("alphaTsv")
    alpha_tsv = "alphaTsv"
    if alpha_tsv_src:
        if os.path.abspath(alpha_tsv_src) != os.path.abspath(alpha_tsv):
            shutil.copyfile(alpha_tsv_src, alpha_tsv)
        log_info(f"Using alphaTsv from: {alpha_tsv_src}")
    else:
        raise FileNotFoundError(
            "Flagger alphaTsv not found. Supply --alpha_tsv with the file or "
            "its containing directory (the Flagger image alone is not enough).")

    # Bind both logical and canonical paths: on migrated clusters the host
    # may resolve /hpcfile to /hpchdd, which is not automatically mounted.
    container_work = os.path.abspath(os.getcwd())
    cov = os.path.join(flagger_dir, f"{prefix}.coverage_file.cov.gz")
    json_file = os.path.join(flagger_dir, f"{prefix}.annotations_path.json")
    bam_host = os.path.realpath(bam)
    bai_host = os.path.realpath(bam + '.bai')
    cov_host = os.path.realpath(cov)
    json_host = os.path.realpath(json_file)
    bed_host = os.path.realpath(bed)
    alpha_host = os.path.realpath(alpha_tsv)
    for source in (bam_host, bai_host, json_host, bed_host, alpha_host):
        if not os.path.isfile(source) or not os.access(source, os.R_OK):
            raise RuntimeError(f"Flagger input missing/unreadable on host: {source}")
    if not os.path.isdir(os.path.dirname(cov_host)):
        raise RuntimeError(f"Flagger output directory missing: {os.path.dirname(cov_host)}")
    binds = {container_work, os.path.realpath(container_work)}
    binds.update(os.path.dirname(p) for p in (bam_host, bai_host, cov_host,
                                             json_host, bed_host, alpha_host))
    bind_flags = ''.join(f"--bind {q(path)}:{q(path)} " for path in sorted(binds))
    for bind in (shlex.split(options.flagger_bind) if options.flagger_bind else []):
        bind_flags += f"--bind {q(bind)} "
    pre = "" if options.no_singularity else (
        f"{q(options.singularity)} exec {bind_flags}{q(options.flagger_sif)} ")

    if not done(cov, options.force):
        if not options.no_singularity:
            probe = ('test -r "$1" && test -r "$2" && test -r "$3" && '
                     'test -r "$4" && test -r "$5" && test -w "$6"')
            try:
                run_command(
                    f"{pre}/bin/sh -c {q(probe)} ahlh-preflight "
                    f"{q(bam_host)} {q(bai_host)} {q(json_host)} "
                    f"{q(bed_host)} {q(alpha_host)} {q(os.path.dirname(cov_host))}",
                    env, stdout_log=step_log(options, "flagger"))
            except RuntimeError as exc:
                raise RuntimeError(
                    "Flagger container cannot read BAM/index/JSON/BED/alphaTsv "
                    "or write its output directory; do not remap HiFi reads. "
                    f"Check --flagger_bind and mounts; BAM={bam_host}; "
                    f"work={container_work}") from exc
        run_command(
            f"{pre}bam2cov --bam {q(bam_host)} "
            f"--output {q(cov_host)} --annotationJson {q(json_host)} "
            f"--threads {options.threads} --baselineAnnotation {q(prefix + '.whole_genome')}",
            env, stdout_log=step_log(options, "flagger"))
        if not done(cov):
            raise RuntimeError(f"Flagger bam2cov returned without a nonempty coverage file: {cov_host}")
    else:
        # A failed bam2cov can leave a nonempty but truncated gzip file. Do
        # not silently reuse that file on --resume.
        try:
            with gzip.open(cov, 'rb') as coverage_stream:
                while coverage_stream.read(1024 * 1024):
                    pass
        except (OSError, EOFError) as exc:
            raise RuntimeError(
                f'Existing Flagger coverage is truncated/invalid: {cov_host}. '
                'Move the damaged .cov.gz aside and rerun with --resume; '
                'the existing indexed BAM will be reused.') from exc
        log_info(f"step_flagger: {cov} exists and gzip is valid, skip bam2cov.")
    if not done(cov):
        raise RuntimeError(f"Flagger coverage file missing/empty: {cov_host}")

    out_dir = os.path.join(flagger_dir, "hmm_flagger_outputs")
    if not done(prediction, options.force):
        shutil.rmtree(out_dir, ignore_errors=True)
        os.makedirs(out_dir, exist_ok=True)
        hmm_threads = getattr(options, "flagger_threads", None) or options.threads
        log_info(f"step_flagger: running hmm_flagger with {hmm_threads} threads "
                 f"(use --flagger_threads to override).")
        run_command(f"{pre}hmm_flagger --input {q(cov_host)} "
                    f"--outputDir {q(os.path.realpath(out_dir))} "
                    f"--alphaTsv {q(alpha_host)} --labelNames Err,Dup,Hap,Col "
                    f"--windowLen {options.window_len} --threads {hmm_threads}",
                    env, stdout_log=step_log(options, "flagger"))

    check_file_exists(prediction, "Flagger final_flagger_prediction.bed")
    return prediction, hap12


def step_add_collapsed(options, hap1_purged, hap2_purged, prediction):
    """
    Rescue Flagger's collapsed segments by appending them to the *other*
    haplotype (see --collapse_mode).

    NOTE: AHLH <= 1.2 copied the result back onto *.purged.fasta. That makes a
    --force re-run append the same collapsed sequences twice (they are already
    inside the purged file). AHLH now keeps *.purged.fasta untouched and only
    produces *.addCollapsed.fa, which is what ragtag consumes.
    """
    prefix = options.prefix
    hap1_col = f"{prefix}.hap1.col"
    hap2_col = f"{prefix}.hap2.col"
    hap1_add = f"{prefix}.hap1.addCollapsed.fa"
    hap2_add = f"{prefix}.hap2.addCollapsed.fa"
    if done([hap1_add, hap2_add], options.force):
        log_info(f"step_add_collapsed: outputs exist, skipping.")
        return hap1_add, hap2_add

    def already_rescued(fasta):
        try:
            names = FastaIndex(fasta).names()
        except Exception:
            return False
        return any("_col_" in n for n in names)

    if already_rescued(hap1_purged) or already_rescued(hap2_purged):
        log_warning(f"step_add_collapsed: {hap1_purged}/{hap2_purged} already "
                    f"contain '*_col_*' sequences (an earlier run copied the "
                    f"rescued set back onto them). Reusing them as-is to avoid "
                    f"duplicating collapsed segments.")
        shutil.copyfile(hap1_purged, hap1_add)
        shutil.copyfile(hap2_purged, hap2_add)
        return hap1_add, hap2_add

    extract_collapsed_sequences(hap1_purged, hap2_purged, prediction,
                                options.collapsed_min_len, hap1_col, hap2_col,
                                mode=options.collapse_mode)
    concatenate_fastas([hap1_purged, hap1_col], hap1_add)
    concatenate_fastas([hap2_purged, hap2_col], hap2_add)
    log_info(f"step_add_collapsed: {hap1_add} / {hap2_add} written "
             f"({hap1_purged} / {hap2_purged} left untouched)")
    return hap1_add, hap2_add


def step_ragtag(options, hap, add_collapsed_fa):
    """
    Run ONLY `ragtag.py scaffold` (AHLH 2.0).

    `ragtag.py correct` is deliberately skipped:
      * it splits contigs at misjoins and renames the pieces with a trailing
        '+' / '-'  (ctg12_+ ...), which is where the name-mangling trouble
        starts;
      * AHLH 2.0 keeps contig names exactly as hifiasm/ragtag emitted them so
        that the FASTA given to juicer and the component ids in the AGP are
        literally the same strings.

    Consequence: the contig set juicer sees is the addCollapsed set
    (purge_dups + rescued collapsed segments), uncorrected.  Misjoins are no
    longer broken, so they show up in Juicebox as strong off-diagonal blocks
    and CANNOT be cut there (Assembly Tools only cuts at contig boundaries).
    Returns only the scaffold AGP.
    """
    prefix = options.prefix
    env = options.activate_env
    ref = options.reference
    scaffold_dir = f"{prefix}_hap{hap}_ragtag"
    scaffold_agp = os.path.join(scaffold_dir, "ragtag.scaffold.agp")

    if done(scaffold_agp, options.force):
        log_info(f"step_ragtag (hap{hap}): {scaffold_agp} exists, skipping.")
        return scaffold_agp

    # Resolve ragtag.py after activating --activate_env inside run_command;
    # shutil.which() here would capture the launch shell's wrong environment.
    ragtag_cmd = "ragtag.py"
    run_command(f"{ragtag_cmd} scaffold -t {options.threads} {q(ref)} "
                f"{q(add_collapsed_fa)} -o {q(scaffold_dir)} --remove-small "
                f"-f {options.ragtag_scaffold_minlen} {options.ragtag_opts}",
                env, stdout_log=step_log(options, f"ragtag_hap{hap}"))
    check_files_existence([scaffold_agp], f"ragtag output (hap{hap})")
    return scaffold_agp


def step_build_hap12(options, correct_fa1, correct_fa2):
    """
    Build the combined hap1+hap2 FASTA that juicer will index and align to
    (${prefix}_hap12_ragtag.correct.fasta; legacy filename, no correct step).

    Preserve input contig identifiers verbatim, including any '+' characters.
    Both Juicer and the .assembly must use exactly these same identifiers.
    """
    prefix = options.prefix
    hap12 = f"{prefix}_hap12_ragtag.correct.fasta"
    mnd = os.path.join(prefix, "aligned", f"{prefix}.mnd")

    if done(hap12, options.force):
        log_info(f"step_build_hap12: {hap12} exists, skipping.")
        return hap12

    # AHLH 2.0: names are kept verbatim (no '+' -> '_p' rewriting).  The AGP
    # component ids therefore match these names character for character, which
    # is what keeps the Juicebox boxes aligned with the heat map.
    log_info(f"step_build_hap12: concatenating {correct_fa1} + {correct_fa2} "
             f"without renaming contigs")
    concatenate_fastas([correct_fa1, correct_fa2], hap12)

    # Names must be unique across hap1+hap2, otherwise bwa/juicer/3d-dna
    # silently work on an ambiguous reference.
    seen, dups = set(), set()
    with open(hap12) as fh:
        for line in fh:
            if line.startswith(">"):
                n = line[1:].split()[0]
                if n in seen:
                    dups.add(n)
                seen.add(n)
    if dups:
        raise RuntimeError(
            f"step_build_hap12: {len(dups)} contig name(s) are shared by hap1 and "
            f"hap2 (e.g. {sorted(dups)[:5]}). Rename them before running juicer.")

    # A .mnd built from the previous (unsanitized) FASTA is unusable.
    if os.path.exists(mnd):
        log_warning(f"step_build_hap12: removing stale {mnd} "
                    f"(it was built from a different contig-name set)")
        os.remove(mnd)
    log_info(f"step_build_hap12: {hap12} written ({len(seen)} sequences)")
    return hap12


def step_make_hapall_assembly(options, agp1, agp2, hap12):
    """
    Convert both ragtag AGPs into a single Juicebox/3d-dna ".assembly"
    (${prefix}.Hapall.assembly).

    The file follows the aidenlab convention:
        >contigName index length     (one line per contig of hap12 FASTA)
        idx1 idx2 -idx3              (one line per ragtag scaffold)

    Writing "contig start end strand" lines (as AHLH <= 1.2 did) makes
    3d-dna's lift-input-mnd-to-asm-mnd.awk abort with
    "Assembly file does not match cprops file. Exiting!", which leaves
    temp.*.asm_mnd.txt empty and no .hic file is produced.
    """
    prefix = options.prefix
    hapall = f"{prefix}.Hapall.assembly"

    if done(hapall, options.force):
        ok, msg = validate_assembly(hapall)
        if ok:
            log_info(f"step_make_hapall_assembly: {hapall} exists and is valid, "
                     f"skipping ({msg}).")
            return hapall
        log_warning(f"step_make_hapall_assembly: existing {hapall} is not a valid "
                    f"3d-dna assembly ({msg}); rebuilding it.")

    # AHLH 2.0: the AGPs are used as-is.  ragtag scaffold copies the component
    # id straight from the FASTA, so AGP ids and FASTA names already agree;
    # rewriting one side but not the other is exactly what shifts the blue
    # contig boxes relative to the red contact blocks in Juicebox.
    interleave = not getattr(options, "no_interleave", False)
    log_info(f"step_make_hapall_assembly: using AGP component ids verbatim "
             f"({'interleaved' if interleave else 'hap1-then-hap2'} order)")

    info = build_assembly_from_agps(
        [("hap1", agp1), ("hap2", agp2)],
        hap12, hapall,
        group_table_out=f"{prefix}.Hapall.groups.tsv",
        interleave=interleave, sanitize=False)
    log_info(f"step_make_hapall_assembly: {info['n_contigs']} contigs, "
             f"{info['n_groups']} ragtag groups, {info['n_unplaced']} unplaced, "
             f"{info['total_length']} bp, Juicebox scale = {info['scale']}")
    ok, msg = validate_assembly(hapall)
    if not ok:
        raise RuntimeError(f"step_make_hapall_assembly: {msg}")
    log_info(f"step_make_hapall_assembly: {msg}")
    return hapall


BWA_INDEX_SUFFIXES = (".amb", ".ann", ".bwt", ".pac", ".sa")


def bwa_index_present(fasta):
    """True when all five bwa index files exist next to `fasta` and are non-empty."""
    return all(os.path.exists(fasta + suf) and os.path.getsize(fasta + suf) > 0
               for suf in BWA_INDEX_SUFFIXES)


def bwa_index_stale(fasta):
    """True when the index next to `fasta` is older than the FASTA itself."""
    idx = fasta + ".amb"
    if not os.path.exists(idx):
        return True
    try:
        return os.path.getmtime(fasta) > os.path.getmtime(idx)
    except OSError:
        return True


def remove_bwa_index(fasta):
    removed = []
    for suf in BWA_INDEX_SUFFIXES:
        path = fasta + suf
        if os.path.lexists(path):
            try:
                os.remove(path)
                removed.append(path)
            except OSError as e:
                log_warning(f"remove_bwa_index: could not remove {path}: {e}")
    return removed


def ensure_bwa_index(fasta, env=None, stdout_log=None, force=False, mirror=None):
    """
    Index `fasta` with bwa unless a complete, up-to-date index is already there.

    bwa writes *.amb/.ann/.bwt/.pac/.sa next to *the path it is given* and does
    NOT resolve symlinks, so the indexed path must be the same string that is
    later handed to juicer.sh via -z.  AHLH indexes the real hap1+hap2 FASTA and
    mirrors the index next to the symlink in <prefix>/references/, so both
    spellings resolve.

    `mirror` is the second path juicer may be given.  When the FASTA has no
    index but `mirror` does (this is exactly what an interrupted / older AHLH
    run leaves behind), the existing index is linked back instead of being
    rebuilt - bwa index of a 1-2 Gb FASTA costs 30-60 min.
    """
    need = force or (not bwa_index_present(fasta)) or bwa_index_stale(fasta)

    if need and not force and mirror and mirror != fasta:
        if bwa_index_present(mirror) and not bwa_index_stale(mirror):
            log_info(f"ensure_bwa_index: reusing existing bwa index found next to "
                     f"{mirror} (linking it next to {fasta}) instead of rebuilding.")
            mirror_bwa_index(mirror, fasta, overwrite=True)
            need = (not bwa_index_present(fasta)) or bwa_index_stale(fasta)

    if not need:
        log_info(f"ensure_bwa_index: bwa index of {fasta} is up to date, skipping.")
        if mirror and mirror != fasta:
            mirror_bwa_index(fasta, mirror, overwrite=True)
        return fasta

    log_info(f"ensure_bwa_index: building bwa index of {fasta} "
             f"(this is the slowest single-threaded step; it is skipped on "
             f"subsequent --resume runs).")
    remove_bwa_index(fasta)
    run_command(f"bwa index {q(fasta)}", env, stdout_log=stdout_log)
    if not bwa_index_present(fasta):
        raise RuntimeError(
            f"bwa index did not produce a complete index for {fasta} "
            f"(expected {', '.join('*' + s for s in BWA_INDEX_SUFFIXES)}). "
            f"Check that bwa is on PATH and that there is enough disk space.")
    log_info(f"ensure_bwa_index: bwa index of {fasta} ready.")
    if mirror and mirror != fasta:
        mirror_bwa_index(fasta, mirror, overwrite=True)
    return fasta


def mirror_bwa_index(src_fasta, dst_fasta, overwrite=False):
    """
    Make the index built for `src_fasta` also visible next to `dst_fasta`
    (cheap: 5 symlinks).  Needed because bwa/juicer resolve symlinks
    inconsistently across versions.  `overwrite=True` replaces stale index
    files left behind by an earlier run.
    """
    made = []
    for suf in BWA_INDEX_SUFFIXES:
        src, dst = src_fasta + suf, dst_fasta + suf
        if not os.path.exists(src):
            continue
        if os.path.lexists(dst):
            # 已经指向同一份索引就什么都不做。少了这个判断，正向镜像会把
            # references/ 里那个真正的索引文件删掉，再软链回一个指向它的
            # 链接 -> 自引用断链（realpath 相等即视为已就位）。
            try:
                if os.path.realpath(dst) == os.path.realpath(src):
                    continue
            except OSError:
                pass
            if not overwrite:
                continue
            try:
                os.remove(dst)
            except OSError as e:
                log_warning(f"mirror_bwa_index: could not refresh {dst}: {e}")
                continue
        try:
            os.symlink(os.path.abspath(src), dst)
            made.append(dst)
        except OSError as e:
            log_warning(f"mirror_bwa_index: could not link {dst}: {e}")
    if made:
        log_info(f"mirror_bwa_index: linked {len(made)} bwa index files next to "
                 f"{dst_fasta}")
    return made


def generate_restriction_sites(fasta, enzyme, output):
    """Generate Juicer site-position text without an external helper script.

    Coordinates are 1-based cut-site starts, with sequence length as the last
    field, matching generate_site_positions.py / Juicer's chrom.sizes input.
    The tail of each FASTA line is carried to the next so motifs crossing
    line boundaries are detected exactly once.
    """
    motifs = {"DpnII": ("GATC",), "MboI": ("GATC",),
              "Sau3AI": ("GATC",), "HindIII": ("AAGCTT",),
              "Arima": ("GATC", "GANTC")}
    if enzyme not in motifs:
        raise ValueError(f"Unsupported restriction enzyme {enzyme!r} without "
                         "generate_site_positions.py. Supported: {', '.join(motifs)}")
    patterns = [re.compile(p.replace("N", "[ACGT]")) for p in motifs[enzyme]]
    flank = max(map(len, motifs[enzyme])) - 1
    nseq = 0
    with open(fasta) as source, open(output, "w") as dest:
        name = None
        length = 0
        carry = ""

        def emit(sequence, first_base, final=False):
            stop = len(sequence) if final else max(0, len(sequence) - flank)
            positions = set()
            for pat in patterns:
                for i in range(stop):
                    if pat.match(sequence, i):
                        positions.add(first_base + i + 1)
            for pos in sorted(positions):
                dest.write(f" {pos}")

        for line in source:
            if line.startswith(">"):
                if name is not None:
                    emit(carry, length - len(carry), final=True)
                    dest.write(f" {length}\n")
                name = line[1:].split()[0]
                nseq += 1
                dest.write(name)
                length, carry = 0, ""
            elif name is not None:
                chunk = line.strip().upper()
                if not chunk:
                    continue
                combined = carry + chunk
                emit(combined, length - len(carry))
                length += len(chunk)
                carry = combined[-flank:] if flank else ""
        if name is not None:
            emit(carry, length - len(carry), final=True)
            dest.write(f" {length}\n")
    if nseq == 0:
        raise RuntimeError(f"No FASTA sequences found in {fasta}")
    return output


def step_juicer(options, hap12):
    """
    Juicer: align Hi-C reads to the combined hap1+hap2 reference and produce
    merged_nodups.txt (.mnd).

    `hap12` is built by step_build_hap12(), i.e. it is the exact FASTA whose
    contig names appear in the .Hapall.assembly.  Keeping one single source of
    names is required for 3d-dna's remapping step to succeed.

    Robustness:
      * generate_site_positions.py is called via wrap_script(), avoiding
        "Permission denied (exit 126)";
      * juicer.sh is allowed to return non-zero, because its final .hic step
        may fail while merged_nodups.txt has already been written;
      * juicer_tools.jar is distributed to all expected locations via
        --juicer_tools_jar;
      * if juicer.sh did not emit merged_nodups.txt (newer juicer needs
        "--assembly" for the old-style mnd), AHLH falls back to
        sam_to_pre.awk on aligned/merged_dedup.bam and tells the user how to
        avoid the problem.
    """
    prefix = options.prefix
    env = options.activate_env
    threads = options.threads
    outdir = os.path.abspath(os.getcwd())
    hap12 = os.path.abspath(hap12)
    hap12_name = os.path.basename(hap12)
    mnd = os.path.join(prefix, "aligned", f"{prefix}.mnd")

    if done(mnd, options.force):
        log_info(f"step_juicer: {mnd} exists, skipping.")
        return mnd, hap12

    juicer_dir = options.juicer_dir or ""
    work = prefix
    for sub in ("references", "fastq", "restriction_sites",
                "scripts", "scripts/common"):
        os.makedirs(os.path.join(work, sub), exist_ok=True)

    common_src = None
    if juicer_dir:
        for cand in (os.path.join(juicer_dir, "CPU", "common"),
                     os.path.join(juicer_dir, "common")):
            if os.path.isdir(cand):
                common_src = cand
                break
    if common_src:
        shutil.rmtree(os.path.join(work, "scripts", "common"), ignore_errors=True)
        shutil.copytree(common_src, os.path.join(work, "scripts", "common"))
    else:
        log_warning("juicer 'common' scripts directory not found "
                    "(--juicer_dir); assuming it is already in PATH.")

    ensure_juicer_tools_jar(options, work_dir=work,
                            juicer_dir=juicer_dir or None,
                            threed_dna_dir=options.threed_dna_dir or None)

    # ------------------------------------------------------------------ #
    # bwa index + -z must point at the SAME path.
    # bwa writes the index next to the path it is given and does NOT resolve
    # symlinks, so indexing <prefix>/references/<hap12> (a symlink) while
    # passing the real file to juicer.sh -z gives
    #   "***! Reference sequence ... does not appear to have been indexed".
    # AHLH indexes the real file and mirrors the index next to the symlink.
    # ------------------------------------------------------------------ #
    ref_link = os.path.join(work, "references", hap12_name)
    if os.path.islink(ref_link) or os.path.exists(ref_link):
        os.remove(ref_link)
    os.symlink(hap12, ref_link)
    ensure_bwa_index(hap12, env, stdout_log=step_log(options, "juicer"),
                     force=options.force, mirror=ref_link)
    if not bwa_index_present(ref_link):
        raise RuntimeError(
            f"bwa index is missing next to {os.path.abspath(ref_link)}, which is "
            f"the path passed to juicer.sh -z. index files found next to "
            f"{hap12}: "
            f"{[s for s in BWA_INDEX_SUFFIXES if os.path.exists(hap12 + s)]}")

    gen_site = "generate_site_positions.py"
    if juicer_dir:
        for cand in (os.path.join(juicer_dir, "misc", gen_site),
                     os.path.join(juicer_dir, gen_site),
                     os.path.join(juicer_dir, "CPU", "common", gen_site)):
            if os.path.exists(cand):
                gen_site = cand
                break
    if gen_site == "generate_site_positions.py":
        bundled = os.path.join(os.path.dirname(os.path.abspath(__file__)), gen_site)
        if os.path.isfile(bundled):
            gen_site = bundled
        elif not which_in_env(gen_site, env):
            gen_site = None
    if gen_site is None:
        log_info(f"Juicer site helper unavailable; generating {options.restriction_enzyme} "
                 "sites with the built-in AHLH implementation.")
        site_txt = os.path.join(work, "references",
                                f"{hap12_name}_{options.restriction_enzyme}.txt")
        generate_restriction_sites(hap12, options.restriction_enzyme, site_txt)
    else:
        gen_site_cmd = wrap_script(gen_site)
        run_command(f"{gen_site_cmd} {options.restriction_enzyme} "
                    f"{q(os.path.join('references', hap12_name))} "
                    f"{q(os.path.join('references', hap12_name))}",
                    env, cwd=work, stdout_log=step_log(options, "juicer"))

    site_txt = os.path.join(work, "references",
                            f"{hap12_name}_{options.restriction_enzyme}.txt")
    if not os.path.exists(site_txt):
        alt = glob.glob(os.path.join(work, "references",
                                     f"{hap12_name}*{options.restriction_enzyme}*.txt"))
        if alt:
            log_warning(f"expected {site_txt}; using {alt[0]}")
            site_txt = alt[0]
    check_file_exists(site_txt, "juicer restriction site positions")

    chrom_sizes = os.path.join(work, "references", f"{hap12_name}.chrom.sizes")
    with open(site_txt) as fh, open(chrom_sizes, "w") as out:
        for line in fh:
            f = line.split()
            if len(f) >= 2:
                out.write(f"{f[0]}\t{f[-1]}\n")
    shutil.copy(site_txt, os.path.join(work, "restriction_sites",
                                       f"{hap12_name}_{options.restriction_enzyme}.txt"))

    for r1 in options.hic1:
        dst = os.path.join(work, "fastq", f"{prefix}.clean_R1.fastq.gz")
        if os.path.islink(dst) or os.path.exists(dst):
            os.remove(dst)
        os.symlink(os.path.abspath(r1), dst)
        break
    for r2 in options.hic2:
        dst = os.path.join(work, "fastq", f"{prefix}.clean_R2.fastq.gz")
        if os.path.islink(dst) or os.path.exists(dst):
            os.remove(dst)
        os.symlink(os.path.abspath(r2), dst)
        break

    _juicer_preflight(work, prefix, hap12_name, chrom_sizes, site_txt, ref_link)

    for d in ("HIC_tmp", "aligned", "splits"):
        shutil.rmtree(os.path.join(work, d), ignore_errors=True)

    juicer_sh = "juicer.sh"
    if juicer_dir:
        for cand in (os.path.join(juicer_dir, "CPU", "juicer.sh"),
                     os.path.join(juicer_dir, "juicer.sh")):
            if os.path.exists(cand):
                juicer_sh = cand
                break

    cmd = (f"bash {q(juicer_sh)} -t {threads} -s {options.restriction_enzyme} "
           f"-g {prefix} -d {q(os.path.join(outdir, work))} "
           f"-D {q(os.path.join(outdir, work))} "
           f"-z {q(os.path.join(outdir, work, 'references', hap12_name))} "
           f"-p {q(os.path.join(outdir, work, 'references', f'{hap12_name}.chrom.sizes'))} "
           f"-y {q(os.path.join(outdir, work, 'restriction_sites', f'{hap12_name}_{options.restriction_enzyme}.txt'))} "
           f"{options.juicer_opts}")

    # Allow non-zero exit: the trailing .hic step may fail without
    # juicer_tools.jar, but merged_nodups.txt has usually been written.
    run_command(cmd, env, stdout_log=step_log(options, "juicer"), check=False)

    merged = os.path.join(work, "aligned", "merged_nodups.txt")
    if not os.path.exists(merged):
        alt = glob.glob(os.path.join(work, "aligned", "*merged_nodups*"))
        if alt:
            log_warning(f"using alternative merged nodups file: {alt[0]}")
            merged = alt[0]
        else:
            merged = _recover_mnd_from_dedup(options, work, juicer_dir, env)
    if not merged or not os.path.exists(merged):
        jlog = step_log(options, "juicer")
        hint = diagnose_juicer_failure(jlog, work)
        raise FileNotFoundError(
            f"juicer did not produce merged_nodups.txt under {work}/aligned.\n"
            f"{hint}\nFull juicer log: {jlog}")
    if os.path.getsize(merged) == 0:
        raise RuntimeError(f"{merged} is empty; juicer alignment produced no "
                           f"contacts. Check {step_log(options, 'juicer')}.")
    if os.path.abspath(merged) != os.path.abspath(mnd):
        shutil.move(merged, mnd)
    log_info(f"step_juicer: {mnd} produced ({os.path.getsize(mnd)} bytes).")
    return mnd, hap12


def _juicer_preflight(work, prefix, hap12_name, chrom_sizes, site_txt, ref_path):
    """
    Fail fast (and loudly) on the handful of things that make juicer.sh abort
    within the first seconds: missing bwa index, missing/empty fastq links,
    empty chrom.sizes / restriction-site file.
    """
    problems = []

    if not bwa_index_present(ref_path):
        problems.append(
            f"bwa index is incomplete next to {ref_path} (the path passed to "
            f"juicer.sh -z). Expected *{', *'.join(BWA_INDEX_SUFFIXES)}.")

    for mate in ("R1", "R2"):
        fq = os.path.join(work, "fastq", f"{prefix}.clean_{mate}.fastq.gz")
        if not os.path.exists(fq):
            problems.append(f"missing Hi-C fastq link: {fq}")

    for path, what in ((chrom_sizes, "chrom.sizes"), (site_txt, "restriction sites")):
        if not os.path.exists(path):
            problems.append(f"missing {what} file: {path}")
        elif os.path.getsize(path) == 0:
            problems.append(f"empty {what} file: {path}")

    if not problems:
        n_chrom = sum(1 for _ in open(chrom_sizes))
        log_info(f"juicer preflight OK: {n_chrom} sequences in chrom.sizes, "
                 f"bwa index present, fastq links present.")
        return True

    for msg in problems:
        log_error(f"juicer preflight: {msg}")
    raise RuntimeError("juicer preflight failed:\n  - " +
                       "\n  - ".join(problems))


def diagnose_juicer_failure(logfile, work="."):
    """
    Turn juicer.sh's own error strings into actionable advice.
    """
    text = ""
    if os.path.exists(logfile):
        with open(logfile, errors="replace") as fh:
            text = fh.read()
    tail_lines = [l for l in text.splitlines() if l.strip().startswith(("***!", "*** "))]
    tail = "\n".join(tail_lines[-5:])

    table = [
        ("does not appear to have been indexed",
         "The path given to juicer.sh -z has no bwa index. AHLH indexes the real "
         "hap1+hap2 FASTA and mirrors the index into <prefix>/references/; if you "
         "moved or renamed the FASTA, run: bwa index <hap12 fasta> and re-run "
         "with --resume."),
        ("does not exist",
         "A path passed to juicer.sh does not exist (usually -z, -p or -y). "
         "Check that <prefix>/references/ and <prefix>/restriction_sites/ contain "
         "the chrom.sizes and *_<enzyme>.txt files."),
        ("No fastq files|no fastq files|fastq files",
         "juicer.sh found no reads in <prefix>/fastq/. It requires names like "
         "*_R1.fastq.gz / *_R2.fastq.gz (AHLH creates <prefix>.clean_R1.fastq.gz)."),
        ("Either inter.hic or inter_30.hic were not created",
         "juicer's own .hic step failed - usually juicer_tools.jar is missing, is "
         "a GPU-only build, or Java ran out of memory. This does NOT block "
         "merged_nodups.txt; pass --juicer_opts '-S early' to stop juicer right "
         "after the .mnd is written."),
        ("Unable to find|command not found",
         "A dependency (bwa / samtools / java / awk) is not on PATH inside the "
         "conda environment given by --activate_env."),
        ("merged_nodups",
         "This juicer version writes merged_dedup.bam instead of the old-style "
         "merged_nodups.txt unless it is started with '--assembly'. Re-run with "
         "--juicer_opts '--assembly'."),
    ]
    for pattern, advice in table:
        if re.search(pattern, text, re.IGNORECASE):
            return f"{advice}\n--- juicer said ---\n{tail}"
    return ("merged_nodups.txt was not written. Common causes: (1) this juicer "
            "version needs '--assembly'; (2) juicer_tools.jar missing; "
            "(3) reference not indexed; (4) no reads matched. "
            f"--- last juicer messages ---\n{tail}")


def _recover_mnd_from_dedup(options, work, juicer_dir, env):
    """
    juicer >= 1.6 writes merged_dedup.bam instead of the old-style
    merged_nodups.txt unless it is called with --assembly. Convert it with
    sam_to_pre.awk when possible.
    """
    cands = (glob.glob(os.path.join(work, "aligned", "merged_dedup*.bam")) +
             glob.glob(os.path.join(work, "aligned", "*dedup*.bam")))
    if not cands:
        return None
    bam = cands[0]
    awk_script = "sam_to_pre.awk"
    if juicer_dir:
        for cand in (os.path.join(juicer_dir, "scripts", awk_script),
                     os.path.join(juicer_dir, "CPU", "common", awk_script),
                     os.path.join(juicer_dir, awk_script)):
            if os.path.exists(cand):
                awk_script = cand
                break
    out = os.path.join(work, "aligned", "merged_nodups.txt")
    log_warning(f"merged_nodups.txt not found; converting {bam} with "
                f"{awk_script} instead (this is equivalent to running juicer.sh "
                f"with --assembly).")
    run_command(f"samtools view -@ {options.threads} -h {q(bam)} | "
                f"awk -v mnd=1 -f {q(awk_script)} > {q(out)}", env,
                stdout_log=step_log(options, "juicer"), check=False)
    if os.path.exists(out) and os.path.getsize(out) > 0:
        return out
    return None


def step_3ddna_visualizer(options, hapall_assembly, mnd):
    """
    3d-dna run-assembly-visualizer: produce the Juicebox .hic file.

    What 3d-dna actually does with the .assembly file
    -------------------------------------------------
    run-assembly-visualizer.sh splits the .assembly into its '>' lines and its
    non-'>' lines and feeds them to lift/lift-input-mnd-to-asm-mnd.awk, which
    treats them as *cprops* and *asm*:

        cprops line : ">contigName index length"   ->  cname[contig]=index
                                                       clength[index]=length
        asm line    : "idx1 idx2 -idx3"            ->  signed contig indices

    For every field of every asm line the awk checks `abs(field) in clength`
    and aborts with "Assembly file does not match cprops file. Exiting!" when
    the check fails.  Consequently an .assembly written in the
    "contig start end strand" style can never be remapped: temp.*.asm_mnd.txt
    stays empty and no .hic is produced.  AHLH therefore validates the file
    before calling 3d-dna and refuses to run on a malformed one.

    Robustness:
      * the .assembly is validated up-front (clear message instead of 60
        identical "does not match cprops" lines);
      * juicer_tools.jar is distributed to CWD and 3d-dna/visualize/ via
        --juicer_tools_jar before running;
      * stale temp.*.asm_mnd.txt / inter.hic / inter_30.hic / *.cprops and old
        .hic files are removed first, so the remapping never reuses an
        outdated contig set;
      * GNU parallel can be switched off (--parallel false, the default),
        because `parallel --pipepart --block 1G` repeats the same awk error
        once per block and hides the real message;
      * the script is allowed to return non-zero; success is judged by the
        presence of a non-empty .hic file.
    """
    prefix = options.prefix
    env = options.activate_env
    mapq = getattr(options, "visualizer_mapq", 0)
    use_parallel = "true" if getattr(options, "parallel", False) else "false"
    hic_expected = f"{prefix}.Hapall.hic"                       # canonical name
    hic_mapq = f"{prefix}.Hapall_{mapq}.hic" if mapq != 1 else hic_expected

    # -------- 0. validate the .assembly before spending hours in juicer ----- #
    ok, msg = validate_assembly(hapall_assembly)
    if not ok:
        raise RuntimeError(
            f"step_3ddna_visualizer: {msg}. 3d-dna would abort with "
            f"\"Assembly file does not match cprops file. Exiting!\". "
            f"Re-run this step with --force so that AHLH rebuilds the "
            f".assembly in the Juicebox format "
            f"('>contigName index length' + lines of signed indices).")
    log_info(f"step_3ddna_visualizer: {msg}")

    # -------- 0b. sanity check: .mnd contig names vs .assembly ------------- #
    n_checked = check_mnd_against_assembly(mnd, hapall_assembly,
                                           n_probe=getattr(options, "mnd_probe", 200000))
    log_info(f"step_3ddna_visualizer: {n_checked} .mnd contig names checked "
             f"against the .assembly.")

    # Do not accept a partially written .hic from a failed Java preprocessor.
    # Existing files from older runs have no completion marker and cannot be
    # validated here; warn rather than silently claiming they are verified.
    marker = hic_expected + ".ahlh.completed"
    if done(hic_expected, options.force) and done(hic_mapq, options.force):
        if not done(marker):
            log_warning(f"Existing {hic_expected} lacks an AHLH completion marker; "
                        "verify it opens in Juicebox before reusing it. A nonempty "
                        ".hic alone does not prove that 3d-dna completed.")
        log_info(f"step_3ddna_visualizer: {hic_expected} exists, skipping.")
        return hic_expected

    # Clear stale 3d-dna caches so it doesn't reuse an outdated cprops.
    for stale in ([hic_expected, hic_mapq, "inter.hic", "inter_30.hic",
                   f"temp.{prefix}.Hapall.asm_mnd.txt"] +
                  glob.glob("temp.*.asm_mnd.txt")):
        if os.path.exists(stale):
            log_info(f"step_3ddna_visualizer: removing stale {stale}")
            try:
                os.remove(stale)
            except OSError:
                pass
    aligned = os.path.join(prefix, "aligned")
    if os.path.isdir(aligned):
        for f in glob.glob(os.path.join(aligned, "*.hic")) + \
                 glob.glob(os.path.join(aligned, "*.cprops")):
            log_info(f"step_3ddna_visualizer: removing stale {f}")
            try:
                os.remove(f)
            except OSError:
                pass

    ensure_juicer_tools_jar(options, work_dir=os.getcwd(),
                            juicer_dir=options.juicer_dir or None,
                            threed_dna_dir=options.threed_dna_dir or None)

    if os.path.exists(marker):
        os.remove(marker)
    script = "run-assembly-visualizer.sh"
    if options.threed_dna_dir:
        script = os.path.join(options.threed_dna_dir, "visualize",
                              "run-assembly-visualizer.sh")
        if not os.path.exists(script):
            script = os.path.join(options.threed_dna_dir,
                                  "run-assembly-visualizer.sh")
    script_cmd = wrap_script(script)
    run_command(f"{script_cmd} -q {mapq} -p {use_parallel} "
                f"{q(hapall_assembly)} {q(os.path.abspath(mnd))} "
                f"> {q(f'{prefix}.hic.log')} 2>&1", env,
                stdout_log=step_log(options, "3ddna"), check=True)
    # Some wrappers return zero even if the Java preprocessor fails. Inspect
    # its own log as well before trusting or marking the resulting .hic.
    visualizer_log = f"{prefix}.hic.log"
    if os.path.isfile(visualizer_log):
        with open(visualizer_log, errors="replace") as stream:
            for line in stream:
                if re.search(r"OutOfMemoryError|Java heap space|GC overhead limit exceeded|"
                             r"Assembly file does not match cprops file", line):
                    raise RuntimeError(f"3d-dna/Java failed despite the wrapper exit status: "
                                       f"{line.strip()} (see {visualizer_log}). "
                                       "Do not use the partial .hic file.")

    produced = None
    for cand in (hic_mapq, hic_expected):
        if os.path.exists(cand) and os.path.getsize(cand) > 0:
            produced = cand
            break
    if produced is None:
        cands = [c for c in glob.glob(f"{prefix}.Hapall*.hic")
                 if os.path.isfile(c) and os.path.getsize(c) > 0]
        if cands:
            produced = max(cands, key=os.path.getmtime)
    if produced is None:
        tail = ""
        logfile = f"{prefix}.hic.log"
        if os.path.exists(logfile):
            with open(logfile) as fh:
                tail = "".join(fh.readlines()[-15:])
        raise FileNotFoundError(
            f"3d-dna did not produce {hic_expected}. Please check {logfile}.\n"
            f"--- last lines of {logfile} ---\n{tail}")
    if os.path.abspath(produced) != os.path.abspath(hic_expected):
        shutil.copyfile(produced, hic_expected)
        log_info(f"step_3ddna_visualizer: copied {produced} -> {hic_expected}")
    with open(marker, "w") as out:
        out.write(f"3d-dna exited successfully; source={produced}\n")
    log_info(f"step_3ddna_visualizer: {hic_expected} generated "
             f"({os.path.getsize(hic_expected)} bytes). "
             f"Open it in Juicebox together with {hapall_assembly}.")
    return hic_expected


def check_mnd_against_assembly(mnd, assembly, n_probe=200000):
    """
    Sample the .mnd and report how many of its contig names are declared in the
    .assembly.  Returns the number of distinct .mnd contig names found.

    3d-dna silently drops every contact whose contig is unknown to the
    assembly; if *all* names are unknown the map ends up empty, so this check
    turns that silent failure into a loud one.
    """
    contigs, _groups = read_assembly(assembly)
    declared = {c[0] for c in contigs}
    seen, unknown = set(), set()
    with open_maybe_gzip(mnd) as fh:
        for i, line in enumerate(fh):
            if i >= n_probe:
                break
            f = line.split()
            if len(f) < 8:
                continue
            for name in (f[1], f[5]):
                seen.add(name)
                if name not in declared:
                    unknown.add(name)
    if seen and not (seen & declared):
        raise RuntimeError(
            f"None of the contig names in {mnd} (e.g. {sorted(seen)[:5]}) is "
            f"declared in {assembly} (e.g. {sorted(declared)[:5]}). "
            f"Juicer and the .assembly were built from different contig-name "
            f"sets; delete the .mnd / hap12 FASTA and rebuild.")
    if unknown:
        log_warning(f"{len(unknown)} contig name(s) in {mnd} are not declared in "
                    f"{assembly} (e.g. {sorted(unknown)[:5]}); their contacts "
                    f"will be dropped by 3d-dna.")
    return len(seen)


def run_assemble(args):
    """
    Stage I: from HiFi + Hi-C reads to a Juicebox-ready .hic / .assembly pair
    and the two haplotype contig sets.
    """
    options = parse_args(args)
    start = time.time()

    outdir = os.path.abspath(options.outdir)
    os.makedirs(outdir, exist_ok=True)

    options.reference = check_file_exists(
        options.reference, "Reference genome (single haplotype, chromosome-level)")
    options.hifi = [os.path.abspath(f) for f in options.hifi]
    options.hic1 = [os.path.abspath(f) for f in options.hic1]
    options.hic2 = [os.path.abspath(f) for f in options.hic2]
    check_files_existence(options.hifi, "HiFi reads")
    check_files_existence(options.hic1 + options.hic2, "Hi-C reads")
    if len(options.hic1) != 1 or len(options.hic2) != 1:
        raise ValueError("assemble uses all --hic1/--hic2 files in hifiasm, "
                         "but Juicer currently uses only the first R1/R2 pair; "
                         "concatenate libraries into ONE paired R1 and ONE paired R2 "
                         "FASTQ before assemble to avoid silently losing reads.")

    os.chdir(outdir)
    configure_logging(log_to_file=True,
                      log_file=os.path.join(outdir, "ahlh.assemble.log"))
    status = load_status()

    log_info(f"===== AHLH assemble (stage I) start: prefix = {options.prefix}, "
             f"threads = {options.threads}, env = "
             f"{options.activate_env or 'current'} =====")
    check_dependencies("assemble", options.activate_env, soft=True)

    gfa1, gfa2 = safe_step("hifiasm", step_hifiasm, status, options.resume, options)
    fa1, fa2 = safe_step("gfa2fasta", step_gfa_to_fasta, status, options.resume,
                         options, gfa1, gfa2)

    if options.skip_purge:
        log_info("step_purge_dups: skipped (--skip_purge).")
        hap1_purged = f"{options.prefix}.hic.hap1.purged.fasta"
        hap2_purged = f"{options.prefix}.hic.hap2.purged.fasta"
        for src, dst in ((fa1, hap1_purged), (fa2, hap2_purged)):
            if not os.path.exists(dst) or options.force:
                shutil.copyfile(src, dst)
    else:
        hap1_purged = safe_step("purge_dups_hap1", step_purge_dups, status,
                                options.resume, options, "1", fa1)
        hap2_purged = safe_step("purge_dups_hap2", step_purge_dups, status,
                                options.resume, options, "2", fa2)

    if options.skip_flagger:
        log_info("step_flagger: skipped (--skip_flagger).")
        hap1_add, hap2_add = hap1_purged, hap2_purged
    else:
        prediction, _ = safe_step("flagger", step_flagger, status, options.resume,
                                  options, hap1_purged, hap2_purged)
        hap1_add, hap2_add = safe_step("add_collapsed", step_add_collapsed, status,
                                       options.resume, options, hap1_purged,
                                       hap2_purged, prediction)

    # ragtag correct is skipped in 2.0 -> the contig set is the addCollapsed
    # set, and hap12 is built from exactly those two files.
    agp1 = safe_step("ragtag_hap1", step_ragtag, status, options.resume,
                     options, "1", hap1_add)
    agp2 = safe_step("ragtag_hap2", step_ragtag, status, options.resume,
                     options, "2", hap2_add)
    # hap12 is built FIRST and is then the single source of contig names for
    # both the .assembly and juicer's .mnd.
    hap12 = safe_step("build_hap12", step_build_hap12, status, options.resume,
                      options, hap1_add, hap2_add)
    hapall_assembly = safe_step("make_assembly", step_make_hapall_assembly,
                                status, options.resume, options, agp1, agp2, hap12)
    mnd, hap12 = safe_step("juicer", step_juicer, status, options.resume,
                           options, hap12)
    hic = safe_step("3ddna", step_3ddna_visualizer, status, options.resume,
                    options, hapall_assembly, mnd)

    elapsed = time.time() - start
    log_info(f"===== AHLH assemble finished in {elapsed:.2f} seconds =====")
    log_info("Outputs for manual curation in Juicebox:")
    log_info(f"    Hi-C map     : {os.path.join(outdir, hic)}")
    log_info(f"    assembly     : {os.path.join(outdir, hapall_assembly)}")
    log_info("Outputs of the two haplotype contig sets:")
    log_info(f"    hap1 contigs : {os.path.join(outdir, hap1_add)}")
    log_info(f"    hap2 contigs : {os.path.join(outdir, hap2_add)}")
    log_info(f"    hap1+hap2    : {os.path.join(outdir, hap12)}")
    log_info("Next step: curate the .assembly in Juicebox, export "
             "'*.review.assembly', then run:")
    log_info(f"    AHLH.py phase --prefix {options.prefix} "
             f"--hap12_fasta {hap12} "
             f"--review_assembly {options.prefix}.Hapall.review.assembly "
             f"--reference <reference.fa> "
             f"--hic1 <R1.fq.gz> --hic2 <R2.fq.gz> --threads {options.threads}")
    return 0


###############################################################################
#   STAGE II  ahlh_phase: juicer post -> minimap2 -> chromosome naming -> hic #
###############################################################################

def locate_tool(name, candidate_dirs, extra_paths=()):
    for d in candidate_dirs:
        if not d:
            continue
        for p in extra_paths:
            cand = os.path.join(d, p, name) if p else os.path.join(d, name)
            if os.path.exists(cand):
                return cand
    return name


def step_mock_agp_phase(options, hap12_fasta):
    prefix = options.prefix
    name = os.path.basename(hap12_fasta)
    agp = os.path.join(prefix, f"{name}.agp")
    if done(agp, options.force):
        log_info(f"step_mock_agp_phase: {agp} exists, skipping.")
        return agp
    os.makedirs(prefix, exist_ok=True)
    mock_agp_file(hap12_fasta, agp)
    return agp


def step_juicer_post(options, review_assembly, liftover_agp, hap12_fasta):
    prefix = options.prefix
    env = options.activate_env
    final_fa = f"{prefix}.Hapall_0.hic.FINAL.fa"
    final_agp = f"{prefix}.Hapall_0.hic.FINAL.agp"
    if done(final_fa, options.force):
        if not any(line.startswith(">") for line in open(final_fa)):
            raise RuntimeError(f"HapHiC post output is empty or contains no sequences: {final_fa}")
        log_info(f"step_juicer_post: {final_fa} exists, skipping.")
        return final_fa, final_agp

    juicer = locate_tool("juicer", [options.haphic_dir], ["utils"])
    juicer_cmd = wrap_script(juicer)
    run_command(f"{juicer_cmd} post -o {q(f'{prefix}.Hapall_0.hic')} "
                f"{q(review_assembly)} {q(liftover_agp)} {q(hap12_fasta)}",
                env, stdout_log=step_log(options, "juicer_post"))
    check_file_exists(final_fa, "HapHiC juicer post output (FINAL.fa)")
    if not os.path.getsize(final_fa) or not any(line.startswith(">") for line in open(final_fa)):
        raise RuntimeError(f"HapHiC post produced no FASTA sequences: {final_fa}; inspect {step_log(options, 'juicer_post')}")
    return final_fa, final_agp


def step_minimap_reference(options, final_fa):
    prefix = options.prefix
    env = options.activate_env
    ref = options.minimap_reference or options.reference
    paf = os.path.join(prefix, f"{prefix}.hic_ref.paf")
    if done(paf, options.force):
        log_info(f"step_minimap_reference: {paf} exists, skipping.")
        return paf
    os.makedirs(prefix, exist_ok=True)
    run_command(f"minimap2 -t {options.threads} -x asm5 --eqx {q(ref)} "
                f"{q(final_fa)} > {q(paf)}", env,
                stdout_log=step_log(options, "minimap2"))
    check_file_exists(paf, "minimap2 PAF against reference")
    return paf


def step_chr_name_strand(options, paf):
    prefix = options.prefix
    xls = os.path.join(prefix, f"{prefix}_scaf_chr_strand_corres.xls")
    if done(xls, options.force):
        with open(xls) as fh:
            entries = [line.split() for line in fh if line.strip()]
        if (len(entries) == options.nchr * options.ploidy and
                all(len(row) >= 3 and row[2] in ('+', '-') for row in entries) and
                len({row[0] for row in entries}) == len(entries)):
            by_chrom = collections.Counter(row[1] for row in entries)
            if (len(by_chrom) == options.nchr and
                    all(count == options.ploidy for count in by_chrom.values())):
                log_info(f"step_chr_name_strand: {xls} exists and passes "
                         "per-chromosome validation, skipping.")
                return xls
        raise RuntimeError(f"Existing chromosome assignment is incomplete/invalid: {xls}. "
                           "Review it and rerun phase with --force only after "
                           "backing up the existing outputs.")
    calc_chr_name_strand(paf, options.ploidy, options.nchr,
                         options.min_align_len, xls,
                         chr_prefix=options.chr_prefix,
                         chr_width=options.chr_width)
    return xls


def step_rename_and_split(options, corres_xls, final_fa):
    prefix = options.prefix
    hapres = f"{prefix}.hapres.chr.scaffold.fa"
    hap1 = f"{prefix}.hap1.chr.fa"
    hap2 = f"{prefix}.hap2.chr.fa"
    hap12 = f"{prefix}.hap12.chr.fa"
    if done([hapres, hap1, hap2, hap12], options.force):
        log_info("step_rename_and_split: outputs exist, skipping.")
        return hapres, hap1, hap2, hap12

    rename_scaf_strand(corres_xls, final_fa, hapres)
    split_hap12(hapres, hap1, hap2)
    n1, n2 = len(FastaIndex(hap1).names()), len(FastaIndex(hap2).names())
    if (n1, n2) != (options.nchr, options.nchr):
        raise RuntimeError(f"Expected {options.nchr} chromosomes per haplotype, "
                           f"found {n1} and {n2}; inspect {corres_xls}.")
    concatenate_fastas([hap1, hap2], hap12)
    return hapres, hap1, hap2, hap12


def check_haphic_plot_environment(options):
    """Preflight HapHiC's Python import before expensive Hi-C remapping."""
    if options.skip_heatmap or done(f"{options.prefix}.hap12.chr.contact_map.pdf", options.force):
        return
    command = f"{prepare_environment(options.activate_env)}python -c 'import portion'"
    result = subprocess.run(command, shell=True, executable="/bin/bash",
                            stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                            universal_newlines=True)
    if result.returncode:
        raise RuntimeError(
            "HapHiC plot needs Python package 'portion' in --activate_env. "
            "Install it into the same environment before phase (e.g. conda "
            "install -c conda-forge portion), or pass --skip_heatmap. "
            f"Import error: {result.stderr.strip()[-600:]}")


def step_hic_heatmap(options, hapres_fasta):
    prefix = options.prefix
    env = options.activate_env
    # The stage-I .hic is the Juicebox curation map, not a BAM and cannot be
    # remapped to the final chromosome FASTA.  Therefore the original Hi-C
    # reads are required here to create the final HapHiC contact map.
    if options.skip_heatmap:
        log_info("step_hic_heatmap: skipped (--skip_heatmap).")
        return None
    heatmap = f"{prefix}.hap12.chr.contact_map.pdf"
    if done(heatmap, options.force):
        log_info(f"step_hic_heatmap: {heatmap} exists, skipping.")
        return heatmap
    check_haphic_plot_environment(options)

    if len(options.hic1) > 1 or len(options.hic2) > 1:
        log_warning("multiple Hi-C read files provided; only the first pair is "
                    "used. Please concatenate them beforehand if you need all.")
    r1 = q(options.hic1[0])
    r2 = q(options.hic2[0])

    bam = f"{prefix}.HiC.bam"
    if not done(bam, options.force):
        run_command(f"bwa index {q(hapres_fasta)}", env,
                    stdout_log=step_log(options, "heatmap"))
        run_command(f"bwa mem -5SP -t {options.threads} {q(hapres_fasta)} "
                    f"{r1} {r2} | samblaster | "
                    f"samtools view - -@ {options.threads} -S -h -b -F 3340 "
                    f"-o {q(bam)}", env,
                    stdout_log=step_log(options, "heatmap"))
        check_file_exists(bam, "filtered Hi-C BAM")

    agp = f"{prefix}.hapres.chr.scaffold.agp"
    mock_agp_file(hapres_fasta, agp)
    haphic = locate_tool("haphic", [options.haphic_dir], [""])
    haphic_cmd = wrap_script(haphic)
    run_command(f"{haphic_cmd} plot {q(agp)} {q(bam)} "
                f"--bin_size {options.bin_size} --min_len {options.plot_min_len} "
                f"--threads {options.threads} {options.plot_opts}",
                env, stdout_log=step_log(options, "heatmap"))

    heatmap = f"{prefix}.hap12.chr.contact_map.pdf"
    if os.path.exists("contact_map.pdf"):
        shutil.move("contact_map.pdf", heatmap)
        log_info(f"step_hic_heatmap: {heatmap} generated.")
        return heatmap
    raise FileNotFoundError("haphic plot exited without contact_map.pdf; "
                            f"check {step_log(options, 'heatmap')}.")


def step_dotplot(options, paf):
    if not options.dotplot_script:
        return None
    prefix = options.prefix
    env = options.activate_env
    chrom_list = ",".join(str(i) for i in range(1, options.nchr + 1))
    out = f"{prefix}.hic_ref_dotplot"
    dotplot_cmd = wrap_script(options.dotplot_script)
    run_command(f"{dotplot_cmd} -i {q(paf)} -o {q(out)} -s -t -m 10000 "
                f"-q 10000 -l -r {chrom_list}", env,
                stdout_log=step_log(options, "dotplot"))
    log_info(f"step_dotplot: {out} generated.")
    return out


def run_phase(args):
    options = parse_args(args)
    start = time.time()

    if options.ploidy != 2:
        raise ValueError("phase currently separates exactly two haplotypes; "
                         "--ploidy must be 2. Other ploidies require a "
                         "different chromosome-assignment/splitting strategy.")
    if options.nchr < 1 or options.min_align_len < 1:
        raise ValueError("--nchr and --min_align_len must be positive")
    outdir = os.path.abspath(options.outdir)
    os.makedirs(outdir, exist_ok=True)

    options.hap12_fasta = os.path.abspath(check_file_exists(
        options.hap12_fasta, "Uncorrected hap1+hap2 contig FASTA (legacy .correct.fasta name)"))
    if not os.path.isfile(options.hap12_fasta) or not os.path.getsize(options.hap12_fasta):
        raise ValueError(f"--hap12_fasta must be a non-empty FASTA FILE: {options.hap12_fasta}")
    options.review_assembly = os.path.abspath(check_file_exists(
        options.review_assembly, "Juicebox curated *.review.assembly"))
    if not os.path.isfile(options.review_assembly) or os.path.getsize(options.review_assembly) == 0:
        raise ValueError(f"--review_assembly must be a non-empty FILE: {options.review_assembly}")
    ok, message = validate_assembly(options.review_assembly, require_index_continuity=False)
    if not ok:
        raise ValueError(f"Invalid --review_assembly: {message}")
    options.reference = os.path.abspath(check_file_exists(
        options.reference, "Reference genome (minimap2)"))
    if options.minimap_reference:
        options.minimap_reference = os.path.abspath(check_file_exists(
            options.minimap_reference, "Reference genome used by minimap2 only"))
    if options.hic:
        hic_file = os.path.abspath(check_file_exists(
            options.hic, "Hi-C map (.hic) of stage I"))
        log_info(f"Hi-C map from stage I: {hic_file}")
    options.hic1 = [os.path.abspath(f) for f in options.hic1]
    options.hic2 = [os.path.abspath(f) for f in options.hic2]
    if len(options.hic1) != len(options.hic2):
        raise ValueError("--hic1 and --hic2 must contain the same number of files")
    if not options.skip_heatmap and (len(options.hic1) != 1 or len(options.hic2) != 1):
        raise ValueError("phase heatmap uses only the first Hi-C read pair; "
                         "concatenate multiple libraries into one R1/R2 pair first.")
    check_files_existence(options.hic1 + options.hic2,
                          "Hi-C reads (for the final heatmap)")

    os.chdir(outdir)
    configure_logging(log_to_file=True,
                      log_file=os.path.join(outdir, "ahlh.phase.log"))
    status = load_status()

    log_info(f"===== AHLH phase (stage II) start: prefix = {options.prefix}, "
             f"ploidy = {options.ploidy}, chromosomes = {options.nchr}, "
             f"threads = {options.threads} =====")
    check_dependencies("phase", options.activate_env, soft=True)
    check_haphic_plot_environment(options)

    liftover_agp = safe_step("mock_agp", step_mock_agp_phase, status,
                             options.resume, options, options.hap12_fasta)
    final_fa, final_agp = safe_step("juicer_post", step_juicer_post, status,
                                    options.resume, options,
                                    options.review_assembly, liftover_agp,
                                    options.hap12_fasta)
    paf = safe_step("minimap2_ref", step_minimap_reference, status,
                    options.resume, options, final_fa)
    corres_xls = safe_step("chr_name_strand", step_chr_name_strand, status,
                           options.resume, options, paf)
    hapres, hap1, hap2, hap12 = safe_step("rename_split", step_rename_and_split,
                                          status, options.resume, options,
                                          corres_xls, final_fa)
    safe_step("dotplot", step_dotplot, status, options.resume, options, paf)
    heatmap = safe_step("heatmap", step_hic_heatmap, status, options.resume,
                        options, hapres)

    elapsed = time.time() - start
    log_info(f"===== AHLH phase finished in {elapsed:.2f} seconds =====")
    log_info("Outputs (haplotype-resolved genome):")
    log_info(f"    haplotype-resolved genome : {os.path.join(outdir, hapres)}")
    log_info(f"    haplotype 1 chromosomes   : {os.path.join(outdir, hap1)}")
    log_info(f"    haplotype 2 chromosomes   : {os.path.join(outdir, hap2)}")
    log_info(f"    hap1 + hap2 chromosomes   : {os.path.join(outdir, hap12)}")
    log_info(f"    Hi-C contact map          : "
             f"{os.path.join(outdir, heatmap) if heatmap else 'skipped'}")
    return 0


###############################################################################
#       STAGE III: evaluate (standalone implementation; no evaluate.py)       #
###############################################################################

def eval_fasta_sequences(path):
    name, length = None, 0
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt') as inp:
        for line in inp:
            if line.startswith('>'):
                if name is not None:
                    yield name, length
                name, length = line[1:].split()[0], 0
            elif name is not None:
                length += len(line.strip())
        if name is not None:
            yield name, length


def eval_nx(path, outfile):
    lengths = sorted((n for _, n in eval_fasta_sequences(path) if n), reverse=True)
    if not lengths:
        raise RuntimeError(f'No sequences in {path}')
    total, acc, result = sum(lengths), 0, {}
    for i, length in enumerate(lengths, 1):
        acc += length
        for cutoff in (50, 90):
            if cutoff not in result and acc * 100 >= total * cutoff:
                result[cutoff] = (length, i)
    outfile.write_text('metric\tvalue\n' + '\n'.join(
        f'{key}\t{value}' for key, value in [
            ('sequences', len(lengths)), ('total_bp', total),
            ('N50', result[50][0]), ('L50', result[50][1]),
            ('N90', result[90][0]), ('L90', result[90][1])]) + '\n')


def eval_log_tail(path, max_lines=35):
    """Return a bounded log tail without loading large tool logs into RAM."""
    try:
        with open(path, errors='replace') as fh:
            return ''.join(collections.deque(fh, maxlen=max_lines)).rstrip()
    except OSError as exc:
        return f'Cannot read {path}: {exc}'


def eval_run(cmd, *, cwd, log, stdout=None, activate_env=None,
             max_hours=None, idle_minutes=None, heartbeat_minutes=5):
    cwd = Path(cwd)
    cwd.mkdir(parents=True, exist_ok=True)
    log = Path(log)
    # Use the same environment for executable lookup and execution. Stage III
    # normally uses --activate_env; KAT can override it via --kat-env.
    env = _EVAL_ACTIVATE_ENV if activate_env is None else activate_env
    prefix = eval_conda_prefix(env) if env else ''
    executable = eval_resolve_tool(cmd[0], prefix)
    if not executable:
        raise RuntimeError(f'Executable unavailable in evaluate environment {prefix or "current"}: {cmd[0]!s}')
    if str(cmd[0]) == 'kat' and prefix:
        expected = os.path.join(prefix, 'bin', 'kat')
        if not os.path.samefile(executable, expected):
            raise RuntimeError(f'--kat-env {prefix} does not contain its own kat executable; '
                               f'resolved {executable} instead of {expected}')
    actual_cmd = [executable, *cmd[1:]]
    quoted = ' '.join(shlex.quote(str(part)) for part in actual_cmd)
    command = f"{prepare_environment(prefix)}exec {quoted}"
    print('+ ' + quoted, flush=True)
    reason = None
    with open(log, 'w') as err:
        err.write(f'Command: {quoted}\nEnvironment: {env or "current"}\n')
        err.flush()
        if max_hours is not None and os.name == 'posix':
            # Only the KAT subprocess is watched; kill its process group after
            # the configured bound so the batch job can report failure.
            out = open(stdout, 'w') if stdout else None
            reason = None
            try:
                process = subprocess.Popen(command, shell=True, executable='/bin/bash',
                                           cwd=cwd, stdout=out or err, stderr=err,
                                           start_new_session=True)
                started = last_log_time = time.monotonic()
                last_log_size = log.stat().st_size
                next_heartbeat = started + heartbeat_minutes * 60
                while True:
                    try:
                        code = process.wait(timeout=30)
                        break
                    except subprocess.TimeoutExpired:
                        now = time.monotonic()
                        size = log.stat().st_size
                        if size != last_log_size:
                            last_log_size, last_log_time = size, now
                        if now >= next_heartbeat:
                            print(f'KAT running {((now-started)/3600):.1f} h; '
                                  f'last log update {((now-last_log_time)/60):.0f} min ago; '
                                  f'log {log}', flush=True)
                            next_heartbeat = now + heartbeat_minutes * 60
                        if now-started >= max_hours*3600:
                            reason = f'wall time exceeded {max_hours} hours'
                        elif idle_minutes and now-last_log_time >= idle_minutes*60:
                            reason = f'no log output for {idle_minutes} minutes'
                        if reason:
                            os.killpg(process.pid, signal.SIGTERM)
                            try:
                                process.wait(timeout=20)
                            except subprocess.TimeoutExpired:
                                os.killpg(process.pid, signal.SIGKILL)
                                process.wait()
                            code = process.returncode or 124
                            break
            except BaseException:
                if 'process' in locals() and process.poll() is None:
                    try:
                        os.killpg(process.pid, signal.SIGTERM)
                        process.wait(timeout=20)
                    except (OSError, subprocess.TimeoutExpired):
                        if process.poll() is None:
                            os.killpg(process.pid, signal.SIGKILL)
                            process.wait()
                raise
            finally:
                if out:
                    out.close()
            result = subprocess.CompletedProcess(cmd, code)
        elif stdout:
            with open(stdout, 'w') as out:
                result = subprocess.run(command, shell=True, executable='/bin/bash', cwd=cwd,
                                        stdout=out, stderr=err, check=False)
        else:
            result = subprocess.run(command, shell=True, executable='/bin/bash', cwd=cwd,
                                    stdout=err, stderr=subprocess.STDOUT, check=False)
    if reason:
        raise RuntimeError(f'KAT stopped: {reason}. {log}\n{eval_log_tail(log)}')
    if result.returncode:
        raise RuntimeError(
            f'Evaluation command failed (exit {result.returncode}): {quoted}\n'
            f'Tool log: {log}\n--- last {35} log lines ---\n{eval_log_tail(log)}')


def eval_piped(left, right, *, cwd, log, output):
    print('+ ' + ' '.join(map(str, left)) + ' | ' + ' '.join(map(str, right)), flush=True)
    with open(log, 'a') as err, open(output, 'wb') as out:
        first = subprocess.Popen(list(map(str, left)), cwd=cwd, stdout=subprocess.PIPE, stderr=err)
        try:
            second = subprocess.Popen(list(map(str, right)), cwd=cwd, stdin=first.stdout,
                                      stdout=out, stderr=err)
            first.stdout.close()
            code2 = second.wait()
            code1 = first.wait()
        except BaseException:
            first.kill()
            first.wait()
            raise
    if code1 or code2:
        raise RuntimeError(f'Pipeline failed ({code1}, {code2}); see {log}')


_EVAL_ACTIVATE_ENV = None


def eval_conda_prefix(env):
    """Resolve a Conda environment by exact name without requiring conda on PATH.

    Prefer the active Python's Conda root so a batch job started with
    .../envs/ahlh-evaluate/bin/python can also find its sibling 'kat' env.
    """
    if not env:
        return os.environ.get('CONDA_PREFIX', '')
    value = os.path.expanduser(str(env))
    if os.path.isabs(value):
        if not os.path.isdir(value):
            raise ValueError(f'Conda environment directory does not exist: {value}')
        return os.path.realpath(value)
    current = os.environ.get('CONDA_PREFIX', '')
    if current and os.path.basename(os.path.normpath(current)) == value:
        return os.path.realpath(current)
    roots = []
    # sys.executable: <conda-root>/envs/<name>/bin/python (or base/bin/python).
    for python_path in (sys.executable, os.path.realpath(sys.executable)):
        python_dir = os.path.dirname(os.path.abspath(python_path))
        prefix = os.path.dirname(python_dir)
        root = os.path.dirname(os.path.dirname(prefix)) if os.path.basename(os.path.dirname(prefix)) == 'envs' else prefix
        if root not in roots and os.path.isfile(os.path.join(root, 'etc', 'profile.d', 'conda.sh')):
            roots.append(root)
    for root in roots:
        candidate = os.path.join(root, 'envs', value)
        if os.path.isdir(candidate):
            return os.path.realpath(candidate)
    # Last resort for installations where the running Python is not Conda's.
    conda_bin = shutil.which('conda')
    if conda_bin:
        try:
            result = subprocess.run([conda_bin, 'env', 'list', '--json'],
                                    stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                    universal_newlines=True, check=True)
        except (OSError, subprocess.CalledProcessError) as exc:
            raise ValueError('Could not query Conda environments; pass the absolute '
                             f'path for --activate_env/--kat-env ({value!r})') from exc
        candidates = [path for path in json.loads(result.stdout).get('envs', [])
                      if os.path.basename(os.path.normpath(path)) == value]
        if len(candidates) == 1:
            return os.path.realpath(candidates[0])
        if len(candidates) > 1:
            raise ValueError(f'Ambiguous Conda environment {value!r}; use an absolute path')
    raise ValueError(f'Conda environment {value!r} not found under the active '
                     f'Python installation ({sys.executable}); conda is not on PATH. '
                     'Pass the absolute path to --activate_env/--kat-env.')


def eval_resolve_tool(tool, activate_env=None):
    """Resolve a command using the SAME conda environment as evaluation.

    An explicit absolute/relative filesystem path is checked as a file rather
    than passed to `which` (which need not accept paths on every cluster).
    For LTR_FINDER_parallel also accept its containing directory.
    """
    tool = str(tool)
    if os.path.isabs(tool) or os.sep in tool:
        path = Path(tool).expanduser().resolve()
        if path.is_dir():
            path = path / 'LTR_FINDER_parallel'
        if path.is_file() and os.access(path, os.X_OK):
            return str(path)
        return ''
    prefix = eval_conda_prefix(activate_env) if activate_env else ''
    if prefix:
        direct = os.path.join(prefix, 'bin', tool)
        if os.path.isfile(direct) and os.access(direct, os.X_OK):
            return direct
    return which_in_env(q(tool), prefix)


def eval_check_tools(names, activate_env=None):
    missing = []
    for tool in names:
        if not str(tool).strip():
            raise ValueError(
                'An executable option is empty. Check --singularity and '
                '--ltr-finder-parallel: command substitution such as '
                '"$(command -v singularity)" expands to an empty string '
                'unless the module is loaded in THIS job before python starts.')
        path = eval_resolve_tool(tool, activate_env)
        if path:
            print(f'    [OK]      {tool}: {path}', flush=True)
        else:
            print(f'    [MISSING] {tool}', flush=True)
            missing.append(tool)
    if missing:
        message = 'Missing executables in selected environment: ' + ', '.join(missing)
        if any(str(t) in missing for t in ('singularity', 'apptainer')):
            message += ('; load the cluster Singularity/Apptainer module, supply '
                        '--singularity /absolute/path/to/apptainer, or use '
                        '--skip flagger (or --no-singularity only when bam2cov '
                        'and hmm_flagger are installed).')
        if any('LTR_FINDER_parallel' in str(t) for t in missing):
            message += ('; --ltr-finder-parallel must point to an executable '
                        'file, not merely its parent directory (or contain '
                        'LTR_FINDER_parallel if a directory is supplied).')
        raise RuntimeError(message)


def eval_check_kat_libraries(activate_env=None):
    """Detect broken KAT/Boost linkage before running expensive evaluations."""
    kat_path = eval_resolve_tool('kat', activate_env)
    if not kat_path:
        return  # eval_check_tools reports missing executables separately
    prefix = eval_conda_prefix(activate_env) if activate_env else ''
    if prefix and not os.path.isfile(os.path.join(prefix, 'bin', 'kat')):
        raise RuntimeError(f'KAT environment {prefix} has no bin/kat; '
                           'do not fall back to kat from another environment')
    command = f"{prepare_environment(prefix)}ldd {q(kat_path)}"
    result = subprocess.run(command, shell=True, executable='/bin/bash',
                            stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                            text=True)
    text = result.stdout + '\n' + result.stderr
    missing = [line.strip() for line in text.splitlines() if 'not found' in line]
    if missing:
        raise RuntimeError(
            f'KAT executable {kat_path} has unresolved shared libraries:\n  '
            + '\n  '.join(missing)
            + '\nInstall a compatible KAT/Boost build in the selected KAT '
              'environment (not necessarily the main evaluate environment); '
              'do not create manual libboost version symlinks. Check again with: '
            + f'ldd {kat_path} | grep "not found"')
    # ldd may return nonzero for wrappers or non-dynamic binaries. Do not
    # misdiagnose these as missing libraries; the command log remains decisive.


def eval_fresh(path, force=False):
    p = Path(path)
    return not force and p.exists() and (p.stat().st_size > 0 if p.is_file() else True)


def eval_concat(paths, target):
    with open(target, 'wb') as out:
        for path in paths:
            opener = gzip.open if str(path).endswith('.gz') else open
            with opener(path, 'rb') as inp:
                shutil.copyfileobj(inp, out, length=1024 * 1024)
                out.write(b'\n')


def eval_prepare_flagger_fasta(source, target, label, force=False):
    """Give each haplotype unique temporary IDs for the combined Flagger FASTA.

    phase outputs chr01..chr12 in BOTH files. Only the evaluation copy is
    renamed; original chromosome FASTAs and subsequent LAI inputs stay intact.
    """
    if eval_fresh(target) and not force and target.stat().st_mtime >= source.stat().st_mtime:
        return
    temporary = target.with_name(target.name + '.tmp')
    seen = set()
    records = 0
    opener = gzip.open if str(source).endswith('.gz') else open
    try:
        with opener(source, 'rt') as inp, temporary.open('w') as out:
            for line in inp:
                if line.startswith('>'):
                    original = line[1:].split()[0]
                    if original in seen:
                        raise ValueError(f'Duplicate chromosome ID within {label}: {original}')
                    seen.add(original)
                    records += 1
                    out.write(f'>{label}__{original}\n')
                else:
                    out.write(line)
        if not records:
            raise ValueError(f'No FASTA sequences in {source}')
        os.replace(temporary, target)
    finally:
        if temporary.exists():
            temporary.unlink()


def eval_flagger(args, root):
    # Separate chromosome sets can legitimately both contain chr01..chr12.
    # Add a temporary haplotype prefix solely for Flagger's combined reference.
    work = root / 'flagger'
    work.mkdir(exist_ok=True)
    h1 = work / f'{args.prefix}.hap1.flagger.fa'
    h2 = work / f'{args.prefix}.hap2.flagger.fa'
    eval_prepare_flagger_fasta(args.hap1_chr, h1, 'hap1', args.force)
    eval_prepare_flagger_fasta(args.hap2_chr, h2, 'hap2', args.force)
    mapping = work / 'chromosome_name_mapping.tsv'
    with mapping.open('w') as out:
        out.write('haplotype\toriginal_name\tflagger_name\n')
        for label, source in (('hap1', args.hap1_chr), ('hap2', args.hap2_chr)):
            for name, _length in eval_fasta_sequences(source):
                out.write(f'{label}\t{name}\t{label}__{name}\n')
    old = Path.cwd()
    opts = argparse.Namespace(
        prefix=args.prefix + '_eval', activate_env=args.activate_env, threads=args.threads,
        flagger_threads=args.flagger_threads, force=args.force,
        hifi=[str(x) for x in args.hifi], alpha_tsv=str(args.alpha_tsv),
        flagger_sif=str(args.flagger_sif or ''), no_singularity=args.no_singularity,
        singularity=args.singularity, flagger_bind=args.flagger_bind or '',
        kmer=15, meryl_source='assembly', meryl_distinct=0.9998, window_len=16000)
    try:
        os.chdir(work)
        prediction, _ = step_flagger(opts, str(h1), str(h2))
        summary = Path(prediction).parent / 'prediction_summary_final.tsv'
        if not summary.is_file() or not summary.stat().st_size:
            raise RuntimeError(f'Flagger did not write non-empty {summary}')
        dest = root / f'{args.prefix}.flagger.prediction_summary_final.tsv'
        shutil.copyfile(summary, dest)
        return dest
    finally:
        os.chdir(old)


def eval_kat_reads(reads, folder, force=False):
    """Validate the first FASTQ/FASTA record; decompress gzip for older KAT.

    KAT 2.0.8 has reported 'Unsupported format' on some gzipped inputs.
    The original reads are never changed. The decompressed copy can be large.
    """
    reads = Path(reads)
    with reads.open('rb') as raw:
        magic = raw.read(2)
    compressed = magic == b'\x1f\x8b'
    if str(reads).endswith('.gz') and not compressed:
        raise ValueError(f'{reads} has .gz suffix but lacks gzip magic bytes')
    opener = gzip.open if compressed else open
    try:
        with opener(reads, 'rt') as fh:
            header = fh.readline().rstrip('\r\n')
            sequence = fh.readline().rstrip('\r\n')
            if not header or not sequence:
                raise ValueError('first sequence record is empty')
            if header.startswith('@'):
                plus = fh.readline().rstrip('\r\n')
                quality = fh.readline().rstrip('\r\n')
                if not plus.startswith('+') or len(quality) != len(sequence):
                    raise ValueError('first FASTQ record has invalid + or quality line')
            elif not header.startswith('>'):
                raise ValueError('first record is neither FASTQ (@) nor FASTA (>)')
    except (OSError, UnicodeError, ValueError) as exc:
        raise ValueError(f'Invalid HiFi input for KAT: {reads}: {exc}') from exc
    if not compressed:
        return reads
    target = folder / ('kat_reads.fastq' if header.startswith('@') else 'kat_reads.fasta')
    if not force and eval_fresh(target) and target.stat().st_mtime >= reads.stat().st_mtime:
        return target
    print(f'Decompressing HiFi reads for KAT to {target}; ensure sufficient disk space.', flush=True)
    temporary = target.with_name(target.name + '.tmp')
    try:
        with gzip.open(reads, 'rb') as src, temporary.open('wb') as dst:
            shutil.copyfileobj(src, dst, length=1024 * 1024)
        os.replace(temporary, target)
    finally:
        if temporary.exists():
            temporary.unlink()
    return target


def eval_validate_kat_matrix(path):
    """Reject truncated KAT matrices before plotting or crash recovery."""
    path = Path(path)
    if not eval_fresh(path):
        raise ValueError(f'KAT matrix absent/empty: {path}')
    rows = columns = None
    data_rows = 0
    in_data = False
    with path.open('rt', errors='replace') as fh:
        for line in fh:
            text = line.strip()
            if not in_data:
                if text.startswith('# Rows:'):
                    rows = int(text.split(':', 1)[1].strip())
                elif text.startswith('# Columns:'):
                    columns = int(text.split(':', 1)[1].strip())
                elif text == '###':
                    in_data = True
                continue
            if not text:
                continue
            data_rows += 1
            if not columns or len(text.split()) != columns:
                raise ValueError(f'KAT matrix malformed at row {data_rows}: {path}')
            if rows is not None and data_rows > rows:
                raise ValueError(f'KAT matrix has excess data rows: {path}')
    if not in_data or not rows or not columns or data_rows != rows:
        raise ValueError(f'KAT matrix header/data incomplete: {path} '
                         f'(rows={rows}, columns={columns}, observed={data_rows})')
    return rows, columns


def eval_kat_postplot_recovery(matrix, log, reads, assembly, prefix):
    """Validate a KAT matrix left by a documented post-COMP plotting crash.

    This checks the matrix's structure, not scientific correctness; the
    caller must opt in and retain the warning in the run log/marker.
    """
    log = Path(log)
    if not log.is_file():
        raise RuntimeError(f'Cannot recover KAT matrix without its command log: {log}')
    tail = eval_log_tail(log, 120)
    if ('KAT COMP completed.' not in tail or
            not any(error in tail for error in ('malloc_consolidate()', 'Error: signal'))):
        raise RuntimeError(f'KAT COMP completion followed by a plotting crash was not '
                           f'confirmed in {log}; refusing to reuse {matrix}.')
    with log.open(errors='replace') as log_file:
        command_line = log_file.readline()
    if (str(reads) not in command_line or str(assembly) not in command_line
            or str(prefix) not in command_line):
        raise RuntimeError(f'KAT recovery input mismatch in {log}; refusing to reuse {matrix}.')
    try:
        dims = eval_validate_kat_matrix(matrix)
    except (OSError, ValueError) as exc:
        raise RuntimeError(f'KAT matrix {matrix} cannot be recovered: {exc}') from exc
    log_warning(f'KAT {Path(prefix).name} exited abnormally AFTER COMP; matrix structure '
                f'verified {dims}. Trying separate plot, not claiming the '
                'original KAT process completed successfully.')
    return dims


def eval_kat(args, root):
    folder = root / 'kat'
    folder.mkdir(exist_ok=True)
    kat_env = args.kat_env or args.activate_env
    if len(args.hifi) != 1:
        raise ValueError('KAT currently requires one --hifi file. Concatenate read files beforehand; '
                         'gzip-compressed FASTQ files can be concatenated as gzip members.')
    reads = eval_kat_reads(args.hifi[0], folder, args.force)
    combined = folder / f'{args.prefix}.hap12.contigs.fa'
    if not eval_fresh(combined, args.force):
        eval_concat((args.hap1_contigs, args.hap2_contigs), combined)
    outputs = []
    for label, assembly in (('hap1', args.hap1_contigs), ('hap2', args.hap2_contigs), ('hap12', combined)):
        prefix = folder / f'{args.prefix}.{label}'
        matrix = Path(str(prefix) + '-main.mx')
        marker = Path(str(prefix) + '.comp.completed')
        image = folder / f'{args.prefix}.{label}.spectra-cn.png'
        if args.force or not (eval_fresh(matrix) and eval_fresh(marker)):
            marker.unlink(missing_ok=True)
            # Check recoverability *before* removing any previous matrix/image.
            # The same opt-in rule applies both to a previous run's log and to
            # a crash produced by this run, so hap1/hap2/hap12 need not each
            # require a separate batch submission.
            recovered = False
            old_log = folder / f'{label}.log'
            if args.kat_recover_postplot and not args.force and eval_fresh(matrix):
                eval_kat_postplot_recovery(matrix, old_log, reads, assembly, prefix)
                recovered = True
            if not recovered:
                matrix.unlink(missing_ok=True)
                image.unlink(missing_ok=True)
                try:
                    eval_run(['kat', 'comp', '-t', args.kat_threads, '-m', 31, reads,
                              assembly, '-o', prefix], cwd=root, log=old_log,
                             activate_env=kat_env, max_hours=args.kat_max_hours,
                             idle_minutes=args.kat_idle_minutes)
                except RuntimeError as exc:
                    if not args.kat_recover_postplot:
                        raise RuntimeError(f'{exc}\nKAT failed. If the log '
                            'confirms COMP completed before a plotting crash, '
                            'rerun with --resume --kat-recover-postplot to '
                            'validate and attempt separate plotting.') from exc
                    # Only this precise failure class may be recovered. All
                    # earlier failures (OOM, timeout, incomplete counting)
                    # must still stop the pipeline without a completion marker.
                    try:
                        eval_kat_postplot_recovery(matrix, old_log, reads, assembly, prefix)
                    except RuntimeError as recovery_error:
                        raise RuntimeError(f'{exc}\nKAT matrix cannot be safely '
                                           f'reused: {recovery_error}') from exc
                    recovered = True
                if not recovered:
                    dims = eval_validate_kat_matrix(matrix)
                    log_info(f'KAT {label} matrix validated: {dims}')
            marker.write_text(f'KAT matrix validated; recovered_postplot_crash={recovered}; '
                              f'matrix={matrix}\n', encoding='utf-8')
        else:
            eval_validate_kat_matrix(matrix)
        if not eval_fresh(image, args.force):
            eval_run(['kat', 'plot', 'spectra-cn', '-o', image, matrix], cwd=root,
                     log=folder / f'{label}.plot.log', activate_env=kat_env,
                     max_hours=args.kat_max_hours, idle_minutes=args.kat_idle_minutes)
        if not eval_fresh(image):
            raise RuntimeError(f'KAT plot not generated: {image}')
        with image.open('rb') as check_png:
            if check_png.read(8) != b'\x89PNG\r\n\x1a\n':
                raise RuntimeError(f'KAT output is not a valid PNG header: {image}')
        outputs.append(image)
    return outputs


def eval_prepare_busco_fasta(source, destination, force=False):
    """Stream-rewrap FASTA to 80 bases/line without reading giant lines into RAM.

    AHLH's assembly FASTA can contain chromosome-sized single lines. BUSCO
    v6 calls BBTools stats.sh, whose Java BufferedReader.readLine() may OOM on
    those lines even though total genome size is modest. Only BUSCO sees the
    reformatted copy; identifiers and base order are unchanged.
    """
    source, destination = Path(source), Path(destination)
    stamp = destination.with_name(destination.name + '.source.json')
    info = {'source': str(source.resolve()), 'size': source.stat().st_size,
            'mtime_ns': source.stat().st_mtime_ns, 'width': 80}
    if not force and eval_fresh(destination) and stamp.is_file():
        try:
            if json.loads(stamp.read_text(encoding='utf-8')) == info:
                return destination
        except (ValueError, OSError):
            pass
    tmp = destination.with_name(destination.name + '.tmp')
    stamp_tmp = stamp.with_name(stamp.name + '.tmp')
    n, bases = 0, 0
    carry = b''
    at_start = True
    opener = gzip.open if str(source).endswith('.gz') else open
    try:
        with opener(source, 'rb') as inp, tmp.open('wb') as out:
            while True:
                chunk = inp.readline(1024 * 1024)
                if not chunk:
                    break
                ended = chunk.endswith(b'\n')
                if at_start and chunk.startswith(b'>'):
                    if not ended:
                        raise ValueError(f'FASTA header exceeds 1 MiB: {source}')
                    if n and carry:
                        out.write(carry + b'\n')
                        carry = b''
                    identifier = chunk[1:].split(None, 1)[0]
                    if not identifier:
                        raise ValueError(f'Empty FASTA identifier: {source}')
                    out.write(b'>' + identifier + b'\n')
                    n += 1
                else:
                    if n == 0:
                        raise ValueError(f'FASTA sequence before first header: {source}')
                    data = carry + chunk.rstrip(b'\r\n')
                    complete = (len(data) // 80) * 80
                    for start in range(0, complete, 80):
                        out.write(data[start:start + 80] + b'\n')
                    carry = data[complete:]
                    bases += len(chunk.rstrip(b'\r\n'))
                at_start = ended
            if carry:
                out.write(carry + b'\n')
        if n == 0 or bases == 0:
            raise ValueError(f'No FASTA bases in {source}')
        os.replace(tmp, destination)
        stamp_tmp.write_text(json.dumps(info, indent=2) + '\n', encoding='utf-8')
        os.replace(stamp_tmp, stamp)
        log_info(f'BUSCO input rewrapped: {n} sequences, {bases} bases -> {destination}')
        return destination
    finally:
        tmp.unlink(missing_ok=True)
        stamp_tmp.unlink(missing_ok=True)


def eval_busco(args, root):
    outputs = []
    for label, assembly in (('hap1', args.hap1_contigs), ('hap2', args.hap2_contigs)):
        work = root / 'busco' / label
        work.mkdir(parents=True, exist_ok=True)
        name = args.prefix + '_' + label + '_contigs'
        summary = work / name
        # BUSCO v5/v6 may place its short summary under the output directory
        # or one level above it. Reuse only nonempty summaries.
        found = [f for f in list(summary.glob('short_summary*.txt')) +
                 list(work.glob(f'short_summary*.{name}.txt')) if eval_fresh(f)]
        if args.force or not found:
            prepared = eval_prepare_busco_fasta(assembly,
                        work / f'{args.prefix}.{label}.busco.rewrapped.fa', args.force)
            cmd = ['busco', '-i', prepared, '-l', args.lineage,
                   '-o', name, '--out_path', work, '-m', 'genome', '-c', args.threads]
            if args.offline:
                cmd.append('--offline')
            if summary.exists():
                # An earlier BUSCO failure leaves an output directory but no
                # summary: BUSCO refuses to start unless explicitly forced.
                cmd.append('-f')
            eval_run(cmd, cwd=root, log=work / 'busco.log')
        found = [f for f in list(summary.glob('short_summary*.txt')) +
                 list(work.glob(f'short_summary*.{name}.txt')) if eval_fresh(f)]
        if not found:
            raise RuntimeError(f'BUSCO short summary missing from {summary}; see {work / "busco.log"}')
        outputs.extend(found)
    return outputs


def eval_qv(args, root):
    folder = root / 'qv'
    folder.mkdir(exist_ok=True)
    db = folder / f'{args.prefix}.hifi.yak'
    if not eval_fresh(db, args.force):
        eval_run(['yak', 'count', '-b37', '-t', args.threads, '-o', db, *args.hifi],
            cwd=root, log=folder / 'yak_count.log')
    if not eval_fresh(db):
        raise RuntimeError(f'yak count output missing: {db}')
    outputs = []
    for label, assembly in (('hap1', args.hap1_contigs), ('hap2', args.hap2_contigs)):
        out = folder / f'{args.prefix}.{label}.hifi.qv.txt'
        if not eval_fresh(out, args.force):
            eval_run(['yak', 'qv', '-t', args.threads, '-l100k', db, assembly],
                cwd=root, log=folder / f'{label}.log', stdout=out)
        if not eval_fresh(out):
            raise RuntimeError(f'yak qv output missing: {out}')
        outputs.append(out)
    return outputs


def eval_lai(args, root):
    outputs = []
    for label, source in (('hap1', args.hap1_chr), ('hap2', args.hap2_chr)):
        work = root / 'lai' / label
        work.mkdir(parents=True, exist_ok=True)
        genome = work / f'{args.prefix}.{label}.chr.fa'
        if not eval_fresh(genome, args.force):
            shutil.copyfile(source, genome)
        output = work / f'{args.prefix}.{label}.LAI'
        if eval_fresh(output, args.force):
            outputs.append(output)
            continue
        idx = work / f'{args.prefix}.{label}'
        harvest = work / f'{args.prefix}.{label}.harvest.scn'
        finder = work / f'{args.prefix}.{label}.finder.scn'
        raw = work / f'{args.prefix}.{label}.rawLTR.scn'
        eval_run(['gt', 'suffixerator', '-db', genome, '-indexname', idx, '-tis', '-suf',
             '-lcp', '-des', '-ssp', '-sds', '-dna'], cwd=work, log=work / 'gt.log')
        eval_run(['gt', 'ltrharvest', '-index', idx, '-minlenltr', 100, '-maxlenltr', 7000,
             '-mintsd', 4, '-maxtsd', 6, '-motif', 'TGCA', '-motifmis', 1,
             '-similar', 85, '-vic', 10, '-seed', 20, '-seqids', 'yes'],
            cwd=work, log=work / 'harvest.log', stdout=harvest)
        eval_run([args.ltr_finder_parallel, '-seq', genome, '-threads', args.threads,
             '-harvest_out', '-size', 1000000, '-time', 300],
            cwd=work, log=work / 'finder.log')
        matches = sorted(work.glob(genome.name + '*.finder.combine.scn'))
        if not matches:
            raise RuntimeError(f'LTR_FINDER_parallel did not generate *.finder.combine.scn in {work}')
        with raw.open('wb') as out:
            for item in [harvest, *matches]:
                with item.open('rb') as inp:
                    shutil.copyfileobj(inp, out)
        eval_run(['LTR_retriever', '-genome', genome, '-inharvest', raw,
             '-threads', args.threads], cwd=work, log=work / 'retriever.log')
        # LTR_retriever may generate LAI when the supporting tools are present.
        # Require its actual non-empty output; do not fabricate a fallback.
        candidates = [p for p in work.glob('*.LAI') if p.stat().st_size and p != output]
        if not candidates:
            raise RuntimeError(f'LTR_retriever did not produce a non-empty .LAI report in {work}; '
                               'inspect retriever.log and install its LAI dependencies.')
        shutil.copyfile(candidates[0], output)
        outputs.append(output)
    return outputs


def eval_add_parser(sub_parsers):
    parser = sub_parsers.add_parser(
        'evaluate', aliases=['ahlh_evaluate'],
        help='Stage III: Flagger, contig Nx, KAT, BUSCO, HiFi-QV and chromosome LAI',
        description=(
            'Stage III: evaluate the two assemblies without changing Stage I/II files.\n'
            'Chromosome FASTAs feed Flagger and LAI; contig FASTAs feed Nx, KAT,\n'
            'BUSCO and yak QV. HiFi reads feed Flagger, KAT and yak.\n'
            'Results are saved in --outdir/PREFIX (default: AHLH/results/PREFIX).\n'
            'Switch-error is not calculated because this command has no Hi-C reads.'),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            'Example:\n'
            '  python3 AHLH.py evaluate --prefix Sample \\\n'
            '    --hap1-chr Sample.hap1.chr.fa --hap2-chr Sample.hap2.chr.fa \\\n'
            '    --hap1-contigs Sample.hap1.addCollapsed.fa \\\n'
            '    --hap2-contigs Sample.hap2.addCollapsed.fa \\\n'
            '    --hifi Sample.hifi.fastq.gz --lineage /data/embryophyta_odb12 \\\n'
            '    --alpha-tsv /data/alphaTsv --flagger-sif /data/flaggerv1.1.0 \\\n'
            '    --ltr-finder-parallel /opt/LTR_FINDER_parallel/LTR_FINDER_parallel\n'
            'Expected outputs: Flagger summary; hap1/hap2 contig Nx, BUSCO and QV;\n'
            'hap1/hap2/hap12 KAT plots; hap1/hap2 chromosome LAI reports.'))
    parser.add_argument('--prefix', required=True, help='Sample prefix for output names and result directory')
    parser.add_argument('--hap1-chr', required=True, type=Path,
                        help='Haplotype 1 chromosome FASTA from phase (Flagger and LAI)')
    parser.add_argument('--hap2-chr', required=True, type=Path,
                        help='Haplotype 2 chromosome FASTA from phase (Flagger and LAI)')
    parser.add_argument('--hap1-contigs', required=True, type=Path,
                        help='Haplotype 1 contig FASTA, e.g. *.hap1.addCollapsed.fa (Nx/KAT/BUSCO/QV)')
    parser.add_argument('--hap2-contigs', required=True, type=Path,
                        help='Haplotype 2 contig FASTA, e.g. *.hap2.addCollapsed.fa (Nx/KAT/BUSCO/QV)')
    parser.add_argument('--hifi', nargs='+', required=True, type=Path,
                        help='HiFi reads FASTQ/FASTA; KAT currently accepts only one file')
    parser.add_argument('--lineage', type=Path,
                        help='Local BUSCO lineage directory (required unless --skip busco)')
    parser.add_argument('--alpha-tsv', type=Path,
                        help='Flagger alphaTsv file (required unless --skip flagger)')
    parser.add_argument('--flagger-sif', type=Path,
                        help='Flagger Singularity/Apptainer image or sandbox (unless --no-singularity)')
    parser.add_argument('--no-singularity', action='store_true',
                        help='Run bam2cov/hmm_flagger from PATH instead of a Flagger image')
    parser.add_argument('--singularity', default='singularity',
                        help='Singularity/Apptainer executable (default: singularity)')
    parser.add_argument('--flagger-bind', default='', help='Optional image bind paths')
    parser.add_argument('--flagger_threads', '--flagger-threads', dest='flagger_threads', type=int, default=4,
                        help='Threads for hmm_flagger (default: 4; underscore form matches Stage I/II)')
    parser.add_argument('--ltr-finder-parallel', default='LTR_FINDER_parallel',
                        help='Path to LTR_FINDER_parallel executable (required for LAI)')
    parser.add_argument('--activate_env', '-env', default=os.environ.get('CONDA_PREFIX', ''),
                        help='Conda environment name or absolute path (default: currently active environment)')
    parser.add_argument('--kat-env', default=None,
                        help='Optional Conda environment for KAT comp/plot only (e.g. kat)')
    parser.add_argument('--kat-recover-postplot', action='store_true',
                        help='Opt-in: validate and reuse a matrix from a KAT crash '
                             'after COMP completed, then try separate plotting')
    parser.add_argument('--kat-threads', type=int, default=8,
                        help='KAT threads, independent of --threads (default: 8; controls memory pressure)')
    parser.add_argument('--kat-max-hours', type=float, default=12,
                        help='Stop an individual KAT command after this many hours (default: 12)')
    parser.add_argument('--kat-idle-minutes', type=float, default=0,
                        help='Optional stop if KAT log does not grow for N minutes; 0 disables (default)')
    parser.add_argument('--resume', action='store_true',
                        help='Resume incomplete modules; reuse verified existing results')
    parser.add_argument('--outdir', type=Path,
                        default=Path(__file__).resolve().parent / 'results',
                        help='Result root (default: AHLH/results; actual outputs under PREFIX/)')
    parser.add_argument('--threads', type=int, default=24,
                        help='Threads for evaluation tools (default: 24)')
    parser.add_argument('--offline', action='store_true',
                        help='BUSCO offline mode; local --lineage dataset required')
    parser.add_argument('--force', action='store_true',
                        help='Rebuild evaluation outputs, even if they already exist')
    parser.add_argument('--skip', nargs='*', default=[],
                        choices=['flagger', 'n50', 'kat', 'busco', 'qv', 'lai'],
                        help='Skip named evaluation modules; e.g. --skip flagger kat')
    return parser


def eval_save_status(path, status):
    temp = path.with_suffix('.json.tmp')
    temp.write_text(json.dumps(status, indent=2, ensure_ascii=False) + '\n', encoding='utf-8')
    os.replace(temp, path)


def eval_run_evaluate(args):
    global _EVAL_ACTIVATE_ENV
    if args.resume and args.force:
        raise ValueError('--resume and --force cannot be used together')
    if args.threads < 1 or args.flagger_threads < 1 or args.kat_threads < 1:
        raise ValueError('thread counts must be positive')
    if args.kat_max_hours <= 0 or args.kat_idle_minutes < 0:
        raise ValueError('--kat-max-hours must be positive and --kat-idle-minutes >= 0')
    args.activate_env = eval_conda_prefix(args.activate_env)
    if args.kat_env and 'kat' not in args.skip:
        args.kat_env = eval_conda_prefix(args.kat_env)
    _EVAL_ACTIVATE_ENV = args.activate_env
    for field in ('hap1_chr','hap2_chr','hap1_contigs','hap2_contigs'):
        p = getattr(args, field).expanduser().resolve()
        if not p.is_file() or not p.stat().st_size:
            raise FileNotFoundError(f'{field} missing or empty: {p}')
        setattr(args, field, p)
    for field, stage, directory in (('lineage', 'busco', True),
                                    ('alpha_tsv', 'flagger', False)):
        value = getattr(args, field)
        if stage in args.skip:
            continue
        if value is None:
            raise ValueError(f'--{field.replace("_", "-")} is required unless --skip {stage}')
        path = value.expanduser().resolve()
        if not (path.is_dir() if directory else path.is_file()):
            raise FileNotFoundError(f'{field} missing or wrong type: {path}')
        if not directory and not path.stat().st_size:
            raise ValueError(f'{field} is empty: {path}')
        setattr(args, field, path)
    args.hifi = [p.expanduser().resolve() for p in args.hifi]
    for p in args.hifi:
        if not p.is_file() or not p.stat().st_size:
            raise FileNotFoundError(f'HiFi reads missing/empty: {p}')
    if len(args.hifi) != 1 and 'kat' not in args.skip:
        raise ValueError('KAT requires exactly one --hifi file; concatenate reads first')
    if 'kat' not in args.skip and args.kat_env is not None and not str(args.kat_env).strip():
        raise ValueError('--kat-env must be a nonempty Conda environment name or absolute path')
    if 'flagger' not in args.skip and not args.no_singularity and not str(args.singularity).strip():
        raise ValueError(
            '--singularity is empty. Load singularity/4.4.1 inside the batch '
            'job BEFORE evaluating $(command -v singularity), or omit '
            '--singularity after loading the module. Verify with '
            'command -v singularity in that same job.')
    if 'lai' not in args.skip and not str(args.ltr_finder_parallel).strip():
        raise ValueError('--ltr-finder-parallel is empty; supply the executable path')
    if not args.no_singularity and 'flagger' not in args.skip:
        if not args.flagger_sif or not args.flagger_sif.exists():
            raise FileNotFoundError('--flagger-sif is required for Flagger (or use --no-singularity)')
        args.flagger_sif = args.flagger_sif.resolve()
        if args.singularity == 'singularity' and not eval_resolve_tool('singularity', args.activate_env):
            apptainer = eval_resolve_tool('apptainer', args.activate_env)
            if apptainer:
                args.singularity = apptainer
                log_info(f'Using Apptainer as Singularity-compatible runtime: {apptainer}')
    if 'lai' not in args.skip:
        resolved = eval_resolve_tool(args.ltr_finder_parallel, args.activate_env)
        if resolved:
            args.ltr_finder_parallel = resolved
    stages = {'flagger': ['meryl','winnowmap','samtools', 'bam2cov', 'hmm_flagger'] if args.no_singularity else ['meryl','winnowmap','samtools', args.singularity],
              'kat': ['kat'], 'busco': ['busco'], 'qv': ['yak'],
              'lai': ['gt', 'LTR_retriever', args.ltr_finder_parallel]}
    needed = sorted({exe for stage, names in stages.items()
                     if stage not in args.skip for exe in names
                     if not (stage == 'kat' and args.kat_env)})
    eval_check_tools(needed, args.activate_env)
    if 'kat' not in args.skip:
        kat_env = args.kat_env or args.activate_env
        if args.kat_env:
            print(f'    Checking KAT in separate environment: {kat_env}', flush=True)
            eval_check_tools(['kat'], kat_env)
        eval_check_kat_libraries(kat_env)
    if 'flagger' not in args.skip:
        for label, source in (('hap1', args.hap1_chr), ('hap2', args.hap2_chr)):
            names = set()
            for name, _length in eval_fasta_sequences(source):
                if name in names:
                    raise ValueError(f'Duplicate chromosome ID within {label}: {name}')
                names.add(name)
    root = args.outdir.expanduser().resolve() / args.prefix
    root.mkdir(parents=True, exist_ok=True)
    configure_logging(log_to_file=True, log_file=str(root / 'ahlh.evaluate.log'))
    status_path = root / 'evaluate.status.json'
    if args.resume and status_path.is_file():
        status = json.loads(status_path.read_text(encoding='utf-8'))
    else:
        status = {}
    log_info(f'===== AHLH evaluate (stage III): prefix={args.prefix}, '
             f'threads={args.threads}, env={args.activate_env or "current"}, '
             f'kat_env={args.kat_env or args.activate_env or "current"} =====')
    log_info('Dependencies and input files checked; skipped modules do not require their tools.')

    def evaluate_step(name, operation):
        try:
            result = operation()
            status[name] = 'Completed'
            eval_save_status(status_path, status)
            return result
        except Exception:
            status[name] = 'Failed'
            eval_save_status(status_path, status)
            raise

    results = {}
    if 'n50' not in args.skip:
        for label, path in [('hap1', args.hap1_contigs), ('hap2', args.hap2_contigs)]:
            out = root / f'{args.prefix}.{label}.contigs.nx.tsv'
            def make_nx(path=path, out=out):
                if args.force or not eval_fresh(out):
                    eval_nx(path, out)
                return out
            results['n50_' + label] = str(evaluate_step('n50_' + label, make_nx))
    tasks = [('flagger', eval_flagger), ('busco', eval_busco),
             ('qv', eval_qv), ('lai', eval_lai), ('kat', eval_kat)]
    for label, fn in tasks:
        if label in args.skip:
            continue
        log_info(f'== Evaluate: {label} ==')
        result = evaluate_step(label, lambda fn=fn: fn(args, root))
        results[label] = str(result) if isinstance(result, Path) else list(map(str, result))
    manifest = root / 'evaluate.outputs.json'
    manifest.write_text(json.dumps(results, indent=2, ensure_ascii=False) + '\n',
                        encoding='utf-8')
    log_info(f'All requested evaluations completed. Manifest: {manifest}')
    return 0


###############################################################################
#                                  CLI parser                                 #
###############################################################################

def parse_args(args):
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser._positionals.title = "Positional arguments"
    parser._optionals.title = "Optional arguments"

    parser.add_argument("--version", "-v", action="store_true", required=False,
                        help="Print version and exit")
    if len(args) == 2 and args[1] in ("--version", "-v"):
        print(f"Version: {VERSION}")
        sys.exit(0)

    sub_parsers = parser.add_subparsers(help="sub-command help", dest="command")
    default_env = os.environ.get("CONDA_PREFIX", "")

    # ------------------------------ assemble ------------------------------ #
    pa = sub_parsers.add_parser(
        "assemble", aliases=["ahlh_assemble"],
        help="Stage I: hifiasm -> purge_dups -> Flagger -> ragtag -> juicer/3d-dna.")
    pa.add_argument("--prefix", "-p", type=str, required=True,
                    help="*** REQUIRED *** Prefix of all output files")
    pa.add_argument("--hifi", type=str, nargs="+", required=True,
                    help="*** REQUIRED *** PacBio HiFi reads (FASTQ/FASTA, gzipped OK)")
    pa.add_argument("--hic1", type=str, nargs="+", required=True,
                    help="*** REQUIRED *** Hi-C reads, mate 1 (*_R1.fastq.gz)")
    pa.add_argument("--hic2", type=str, nargs="+", required=True,
                    help="*** REQUIRED *** Hi-C reads, mate 2 (*_R2.fastq.gz)")
    pa.add_argument("--reference", "-r", type=str, required=True,
                    help="*** REQUIRED *** Single chromosome-level reference genome FASTA")
    pa.add_argument("--outdir", "-o", type=str, default=".",
                    help="Working directory (default = current directory)")
    pa.add_argument("--threads", "-t", type=int, default=50,
                    help="Number of CPU threads (default = 50)")
    pa.add_argument("--activate_env", "-env", type=str, default=default_env,
                    help="Conda environment containing all dependencies")
    pa.add_argument("--resume", action="store_true",
                    help="Resume the pipeline from the last completed step")
    pa.add_argument("--force", action="store_true",
                    help="Re-run every step even if outputs exist")

    pa.add_argument("--hifiasm_l", type=int, default=3,
                    help="hifiasm -l (purge level, default = 3)")
    pa.add_argument("--hifiasm_opts", type=str, default="",
                    help="Additional hifiasm options")
    pa.add_argument("--skip_purge", action="store_true",
                    help="Skip purge_dups and use primary contigs directly")
    pa.add_argument("--purge_f", type=float, default=0.2,
                    help="purge_dups -f (default = 0.2)")
    pa.add_argument("--purge_dups_opts", type=str, default="-2",
                    help="Additional purge_dups options (default = '-2')")
    pa.add_argument("--skip_flagger", action="store_true",
                    help="Skip Flagger (no collapsed detection / rescue)")
    pa.add_argument("--flagger_sif", type=str, default="",
                    help="Path to the Flagger singularity image")
    pa.add_argument("--singularity", type=str, default="singularity",
                    help="Path to the singularity executable (default = singularity)")
    pa.add_argument("--flagger_bind", type=str, default="",
                    help="Extra --bind paths for singularity")
    pa.add_argument("--no_singularity", action="store_true",
                    help="Run bam2cov / hmm_flagger directly from the conda env")
    pa.add_argument("--alpha_tsv", type=str, default="",
                    help="Path to alphaTsv (file OR containing directory)")
    pa.add_argument("--flagger_threads", type=int, default=None,
                    help="Threads used by hmm_flagger only. Default = --threads. "
                         "Set to a small number (e.g. 4) if hmm_flagger segfaults.")
    pa.add_argument("--kmer", type=int, default=15,
                    help="k-mer size for meryl (default = 15)")
    pa.add_argument("--meryl_distinct", type=float, default=0.9998,
                    help="meryl print greater-than distinct=... (default = 0.9998)")
    pa.add_argument("--meryl_source", type=str, choices=["reads", "assembly"],
                    default="assembly",
                    help="Count k-mers from HiFi reads or assembly (default = assembly)")
    pa.add_argument("--window_len", type=int, default=16000,
                    help="hmm_flagger --windowLen (default = 16000)")
    pa.add_argument("--collapsed_min_len", type=int, default=100000,
                    help="Minimum collapsed segment length to rescue (default = 100000 bp)")
    pa.add_argument("--collapse_mode", type=str,
                    choices=["missing", "both", "self"], default="missing",
                    help="Which haplotype collapsed sequences are added to "
                         "(default = missing)")
    pa.add_argument("--no_interleave", action="store_true",
                    help="Write the .assembly hap1-then-hap2 instead of "
                         "interleaving homologous groups (1A,1B,2A,2B,...)")
    pa.add_argument("--ragtag_correct_minlen", type=int, default=100000,
                    help="DEPRECATED / unused in 2.0: ragtag correct is no "
                         "longer run, so this value has no effect")
    pa.add_argument("--ragtag_scaffold_minlen", type=int, default=10000,
                    help="ragtag scaffold -f (default = 10000)")
    pa.add_argument("--ragtag_opts", type=str, default="",
                    help="Additional ragtag.py options")
    pa.add_argument("--always_suffix", action="store_true",
                    help="Always add _H1 / _H2 suffixes in the merged .Hapall.assembly")
    pa.add_argument("--restriction_enzyme", type=str, default="DpnII",
                    help="Restriction enzyme of the Hi-C library (default = DpnII)")
    pa.add_argument("--juicer_dir", type=str, default="",
                    help="Directory of juicer (with CPU/juicer.sh); empty = use PATH")
    pa.add_argument("--juicer_opts", type=str, default="",
                    help="Additional juicer.sh options. juicer >= 1.6 needs "
                         "'--assembly' (or '-a') to write the old-style "
                         "merged_nodups.txt that 3d-dna consumes; AHLH falls back "
                         "to sam_to_pre.awk on merged_dedup.bam if it is missing.")
    pa.add_argument("--parallel", type=lambda x: str(x).lower() == "true",
                    choices=[True, False], default=False,
                    help="Let run-assembly-visualizer.sh use GNU parallel "
                         "(default = False). With parallel on, 3d-dna repeats the "
                         "same awk error once per 1 Gb block, which hides the "
                         "real message in *.hic.log.")
    pa.add_argument("--visualizer_mapq", type=int, default=0,
                    help="run-assembly-visualizer.sh -q (default = 0, i.e. all "
                         "contacts are shown; the .hic is written as "
                         "<prefix>.Hapall_0.hic and copied to <prefix>.Hapall.hic)")
    pa.add_argument("--mnd_probe", type=int, default=200000,
                    help="Number of .mnd lines sampled when cross-checking contig "
                         "names against the .assembly (default = 200000)")
    pa.add_argument("--juicer_tools_jar", type=str, default="",
                    help="Path to juicer_tools.jar. It will be copied to the "
                         "directories where juicer.sh and 3d-dna look for it.")
    pa.add_argument("--threed_dna_dir", type=str, default="",
                    help="Directory of 3d-dna (with visualize/run-assembly-visualizer.sh)")

    # -------------------------------- phase ------------------------------- #
    pp = sub_parsers.add_parser(
        "phase", aliases=["ahlh_phase"],
        help="Stage II: juicer post -> minimap2 -> naming/orientation "
             "-> hap1/hap2 + Hi-C map.")
    pp.add_argument("--prefix", "-p", type=str, required=True,
                    help="*** REQUIRED *** Prefix (same as stage I)")
    pp.add_argument("--hap12_fasta", type=str, required=True,
                    help="*** REQUIRED *** combined uncorrected hap1+hap2 contig FASTA from assemble (legacy filename: *_hap12_ragtag.correct.fasta)")
    pp.add_argument("--review_assembly", type=str, required=True,
                    help="*** REQUIRED *** *.review.assembly exported by Juicebox")
    pp.add_argument("--reference", "-r", type=str, required=True,
                    help="*** REQUIRED *** Single reference genome FASTA (minimap2)")
    pp.add_argument("--minimap_reference", type=str, default=None,
                    help="Override the reference used by minimap2 (default = --reference)")
    pp.add_argument("--hic", type=str, required=True,
                    help="*** REQUIRED *** .hic produced by stage I; validated as the manual-curation map")
    pp.add_argument("--hic1", type=str, nargs="+", required=True,
                    help="*** REQUIRED *** Hi-C reads, mate 1 (used to build the final heatmap)")
    pp.add_argument("--hic2", type=str, nargs="+", required=True,
                    help="*** REQUIRED *** Hi-C reads, mate 2 (used to build the final heatmap)")
    pp.add_argument("--outdir", "-o", type=str, default=".",
                    help="Working directory (default = current directory)")
    pp.add_argument("--threads", "-t", type=int, default=44,
                    help="Number of CPU threads (default = 44)")
    pp.add_argument("--activate_env", "-env", type=str, default=default_env,
                    help="Conda environment containing all dependencies")
    pp.add_argument("--resume", action="store_true",
                    help="Resume the pipeline from the last completed step")
    pp.add_argument("--force", action="store_true",
                    help="Re-run every step even if outputs exist")
    pp.add_argument("--ploidy", type=int, default=2,
                    help="Ploidy / number of haplotypes (default = 2)")
    pp.add_argument("--nchr", type=int, default=12,
                    help="Number of reference chromosomes (default = 12, tomato)")
    pp.add_argument("--min_align_len", type=int, default=4000000,
                    help="Minimum alignment length for chromosome assignment "
                         "(default = 4 Mb)")
    pp.add_argument("--chr_prefix", type=str, default="chr",
                    help="Prefix of output chromosome names (default = chr). "
                         "Pass an empty string to keep the reference names "
                         "verbatim (e.g. SL4.0ch01).")
    pp.add_argument("--chr_width", type=int, default=2,
                    help="Zero padding of the chromosome number when --chr_prefix "
                         "is used (default = 2, i.e. chr01)")
    pp.add_argument("--haphic_dir", type=str, default="",
                    help="Directory of HapHiC (with haphic and utils/juicer)")
    pp.add_argument("--bin_size", type=int, default=500,
                    help="Bin size (kb) for haphic plot (default = 500)")
    pp.add_argument("--plot_min_len", type=int, default=1,
                    help="Minimum scaffold length (Mb) for haphic plot (default = 1)")
    pp.add_argument("--plot_opts", type=str, default="",
                    help="Additional 'haphic plot' options")
    pp.add_argument("--skip_heatmap", action="store_true",
                    help="Skip the final Hi-C heatmap")
    pp.add_argument("--dotplot_script", type=str, default="",
                    help="Path of pafCoordsDotPlotly.R (optional dot plot)")

    # ------------------------------- evaluate ----------------------------- #
    eval_add_parser(sub_parsers)

    # -------------------------------- check ------------------------------- #
    pc = sub_parsers.add_parser("check", aliases=["ahlh_check"],
                                help="Check dependencies for AHLH.")
    pc.add_argument("--module", "-m", type=str, default="all",
                    choices=["all", "assemble", "purge", "flagger", "phase", "evaluate"],
                    help="Module to check (default = all)")
    pc.add_argument("--activate_env", "-env", type=str, default=default_env,
                    help="Conda environment to check")

    if len(args) == 1:
        parser.print_help(sys.stderr)
        sys.exit(1)

    return parser.parse_args(args[1:])


###############################################################################
#                                    main                                     #
###############################################################################

def run_check(options):
    modules = (["assemble", "purge", "flagger", "phase", "evaluate"]
               if options.module == "all" else [options.module])
    all_ok = True
    for m in modules:
        ok, _ = check_dependencies(m, options.activate_env, soft=True)
        all_ok = all_ok and ok
    if "evaluate" in modules:
        log_warning("evaluate check verifies default executable names only. "
                    "Flagger image/alphaTsv, BUSCO lineage, LTR_FINDER_parallel "
                    "custom path and optional --no-singularity dependencies "
                    "must be checked with the actual evaluate arguments; "
                    "preflight runs before evaluation work.")
    if not all_ok:
        log_error(
            f"One or more dependencies are not installed in "
            f"'{options.activate_env or os.environ.get('CONDA_PREFIX', 'the current environment')}'. "
            f"Please install missing tools in the selected environment; "
            f"see environment.yml or environment.evaluate.yml and README.md.")
    else:
        log_info("All dependencies are installed.")
    return 0 if all_ok else 1


if __name__ == "__main__":
    a = parse_args(sys.argv)

    if a.command in ("assemble", "ahlh_assemble"):
        print(datetime.now(), "#### Starting AHLH assemble (stage I) ")
        start_time = time.time()
        run_assemble(sys.argv)
        print(datetime.now(),
              f"#### AHLH assemble completed in "
              f"{time.time() - start_time:.2f} seconds.")

    elif a.command in ("phase", "ahlh_phase"):
        print(datetime.now(), "#### Starting AHLH phase (stage II) ")
        start_time = time.time()
        run_phase(sys.argv)
        print(datetime.now(),
              f"#### AHLH phase completed in "
              f"{time.time() - start_time:.2f} seconds.")

    elif a.command in ("evaluate", "ahlh_evaluate"):
        sys.exit(eval_run_evaluate(a))

    elif a.command in ("check", "ahlh_check"):
        sys.exit(run_check(a))