# AHLH

**AHLH** is a Python-driven workflow for exploring potentially collapsed regions in low-heterozygosity, haplotype-resolved genome assemblies. It connects HiFi and Hi-C assembly, coverage-based candidate detection, reference-guided scaffolding, manual Juicebox curation, and post-assembly assessment through a single entry point: `AHLH.py`.

AHLH exposes four subcommands:

- **`AHLH.py assemble`** — build two HiFi/Hi-C contig sets; use Flagger to identify candidate collapsed (`Col`) intervals; insert *proxy copies* into the putatively missing haplotype; scaffold and prepare a paired `.hic`/`.assembly` for Juicebox.
- **`AHLH.py phase`** — apply a manually curated `.review.assembly`; build chromosome-scale scaffolds, name and orient them relative to a haploid reference, and generate a final Hi-C contact map.
- **`AHLH.py evaluate`** — run Flagger reassessment, contig Nx, KAT spectra-CN, BUSCO, HiFi-k-mer QV, and chromosome LAI.
- **`AHLH.py check`** — inspect executable availability for a selected stage; it is **not** a container, dataset, ABI, or end-to-end validator.


## Table of contents

- [Requirements](#-requirements)
  - [Stage I — assemble](#stage-i--assemble)
  - [Stage II — phase](#stage-ii--phase)
  - [Stage III — evaluate](#stage-iii--evaluate)
- [External software beyond Conda](#external-software-and-resources-beyond-the-conda-yaml-files)
- [Installation and checks](#-installation-and-checks)
- [Workflow design](#-workflow-design)
- [Usage](#-usage)
  - [1. Assemble](#1-assemble)
  - [2. Curate in Juicebox](#2-curate-in-juicebox)
  - [3. Phase](#3-phase)
  - [4. Evaluate](#4-evaluate)
- [Outputs](#-outputs)

## Requirements

AHLH requires **Linux and Python ≥3.8**; Python 3.11 is recommended for Stage III. Reserve compute-node CPU, RAM, disk, and Java heap according to genome size and Hi-C/HiFi depth. **External software is not bundled with `AHLH.py`.** The Conda YAML files in the parent directory are best-effort specifications rather than tested lockfiles; install and validate each package on the target cluster.

### Stage I — assemble

| Tool/resource | Purpose |
|---|---|
| hifiasm; HiFi reads; matched Hi-C R1/R2 | Initial haplotype-aware contig assembly |
| minimap2; `pbcstat`, `calcuts`, `split_fa`, `purge_dups`, `get_seqs` | Per-haplotype redundancy assessment and purging |
| meryl; winnowmap; samtools; Flagger image or executables; `alphaTsv` | HiFi mapping, coverage model, `Col` candidate calls |
| One haploid chromosome-level reference; RagTag | Scaffold each candidate haplotype separately; **no `ragtag correct`** |
| bwa; Juicer; juicer_tools.jar; Java; 3D-DNA | Map Hi-C reads, build `.mnd` and Juicebox-ready `.hic` |

### Stage II — phase

| Tool/resource | Purpose |
|---|---|
| Manually exported Juicebox `.review.assembly` and the Stage I combined FASTA | Apply contig ordering/orientation |
| HapHiC `utils/juicer`; minimap2; haploid reference | Post-curation scaffolds, chromosome IDs and orientation |
| bwa; samblaster; samtools; HapHiC `plot`; Python `portion` | Remap Hi-C reads to the final assembly and draw a contact map |

### Stage III — evaluate

| Tool/resource | Purpose |
|---|---|
| Flagger image/`alphaTsv`; winnowmap, meryl, samtools | Reassess combined **chromosome** FASTAs |
| KAT (optional separate Conda environment) | Three spectra-CN comparisons: hap1, hap2, combined contigs |
| BUSCO and a locally accessible lineage dataset | Genome-mode assessment of **contig** FASTAs |
| yak | HiFi-k-mer-based contig QV; not independent sequencing validation |
| GenomeTools `gt`; LTR_FINDER_parallel; LTR_retriever and supporting tools | LAI of each final chromosome set |

Flagger's container image, `alphaTsv`, BUSCO lineage data, LTR_FINDER_parallel and installation-specific Juicer/3D-DNA/HapHiC paths must be supplied separately. `switcherror.sh` is **not** implemented as an evaluate metric: it needs additional Hi-C and variant inputs.

## External software and resources beyond the Conda YAML files

The supplied Conda environment files are **starting points**, not a complete deployment. AHLH invokes installed scripts, containerized programs, Java tools, and large reference datasets. Availability of an executable on `PATH` does not prove that its bundled data, helper scripts, shared libraries, and compute-node mounts work. Deploy and test the following components separately. Some versions of these tools *may* be available through package managers on some systems; the instructions below reflect the directory-based, container-based and cluster installations actually expected by this workflow, rather than asserting that Conda installation is universally impossible.

### Flagger (Stages I and III)

AHLH uses host-side **meryl**, **winnowmap** and **samtools** to build and index a HiFi-to-combined-haplotype BAM. It then invokes `bam2cov` and `hmm_flagger` inside a Flagger Singularity/Apptainer image or sandbox. Supply:

- `--flagger_sif /absolute/path/to/flaggerv1.1.0` for `assemble`, or `--flagger-sif ...` for `evaluate`. The option accepts the installed image/sandbox path expected by `singularity exec`; **do not assume that downloading the image also installs the host container runtime**.
- `--alpha_tsv /absolute/path/to/alphaTsv` for `assemble`, or `--alpha-tsv ...` for `evaluate`. This is an actual, readable Flagger HMM parameter file, **not** the BUSCO lineage directory.
- A working **Singularity or Apptainer** runtime on the compute node. If supplied by a cluster module, load that module in the **batch job**, not just in a login shell. Use `--singularity /absolute/path/to/runtime` when needed.
- Container bind mounts allowing both the host's **canonical** BAM, BAM index, annotation JSON, BED and alphaTsv paths to be read inside the image, and allowing coverage/prediction outputs to be written. On migrated storage, the host's `/hpcfile` symlinks may resolve to `/hpchdd`, whereas the container may not mount both trees. `--flagger_bind` / `--flagger-bind` supplies additional mount paths. In Stage III the script performs a container-side readability preflight; failing that preflight is **not evidence that the BAM needs to be regenerated**.

For a site installation, check the exact image syntax and runtime locally (examples; replace paths):

```bash
command -v singularity || command -v apptainer
singularity --version
singularity exec /software/flaggerv1.1.0 /bin/sh -c 'command -v bam2cov; command -v hmm_flagger'
ls -lh /software/alphaTsv
```

`--no_singularity` (`assemble`) / `--no-singularity` (`evaluate`) is a **different installation mode**: both `bam2cov` and `hmm_flagger`, including their libraries and model resources, must already work outside a container. It is not a switch that makes Flagger unnecessary. Stage I's `--skip_flagger` explicitly omits collapsed-region candidate detection and proxy rescue; Stage III's `--skip flagger` omits its reassessment.

### Juicer, juicer_tools.jar and 3D-DNA (Stage I)

AHLH expects the installed **CPU Juicer scripts**, usually at:

```text
JUICER_DIR/CPU/juicer.sh
JUICER_DIR/CPU/common/
```

Supply `--juicer_dir JUICER_DIR`. Juicer's alignment pipeline builds a deduplicated contact list (`<prefix>/aligned/<prefix>.mnd`); AHLH stages a reference, a BWA index, a chromosome-size file, restriction-site positions and one matched R1/R2 FASTQ pair. An optional `generate_site_positions.py` may come from Juicer; for DpnII, MboI, Sau3AI, HindIII and Arima the script also contains a tested built-in fallback. Other enzymes need a compatible helper or additional implementation. **Juicer releases have different options and output conventions**: confirm that your installed `juicer.sh` produces a nonempty old-style contact list that the selected 3D-DNA visualization script accepts. Some installations require `--juicer_opts '-S early'` or `--juicer_opts '--assembly'`; choose only after inspecting `juicer.sh` help and the resulting files. A path/command check alone is insufficient.

3D-DNA is a **separate installation**, not a Juicer subcommand. Supply `--threed_dna_dir THREED_DNA_DIR`; AHLH looks for:

```text
THREED_DNA_DIR/visualize/run-assembly-visualizer.sh
```

Also provide a compatible, readable `--juicer_tools_jar /absolute/path/to/juicer_tools.jar` and a functioning **Java runtime**. AHLH attempts to stage the jar where Juicer/3D-DNA look for it. On shared installations those target directories may be read-only: verify the jar is accessible in the required locations and review any warnings instead of assuming the copy succeeded. Some visualization steps need GNU `awk`, standard Unix utilities and, if enabled, GNU parallel.

```bash
test -f /software/juicer/CPU/juicer.sh
test -d /software/juicer/CPU/common
test -f /software/3d-dna/visualize/run-assembly-visualizer.sh
test -s /software/juicer_tools.jar
command -v bwa; command -v java; java -version
```

**Memory and provenance:** a very large `.mnd` can require substantial disk and Java heap. Set `_JAVA_OPTIONS=-Xmx...` **inside the scheduler job** only after requesting enough physical memory for the Java heap plus other processes. Check the actual job's `*.hic.log` for `OutOfMemoryError`, Java heap errors, and cprops mismatch. A nonzero 3D-DNA return or a nonempty partial `.hic` is **not** a successful map. Pair each `.hic` with the `.assembly` and FASTA/`.mnd` from the **same run**; interleaving homolog groups does not correct mixed provenance or mismatched contig IDs.

### Juicebox (manual checkpoint between Stages I and II)

Juicebox is an **interactive** curation step, not a tool launched automatically by `assemble` or `phase`. Open the paired Stage I `.hic` and `.assembly`, inspect homologous chromosomes and possible misjoins, and export `<prefix>.Hapall.review.assembly`. Stage II requires that export as a **real, nonempty file**, not a directory. Record which `.hic` and initial `.assembly` were used when exporting it. Juicebox may be installed on a workstation rather than on the compute cluster.

### HapHiC (Stage II)

HapHiC is distinct from both Juicer and 3D-DNA. Supply `--haphic_dir /absolute/path/to/HapHiC`, with a usable `utils/juicer` postprocessor and `haphic` plotting executable (or commands on `PATH`). `juicer post` applies the reviewed assembly to the matching Stage I contig FASTA; `haphic plot` produces the **final** Hi-C PDF from a freshly aligned/filtered Hi-C BAM. The Stage I `.hic` is a manual-review input/check and **cannot substitute** for the original Hi-C R1/R2 reads during final plotting. Check the installed `haphic plot` CLI and its Python runtime; the `portion` module was missing on one site and is preflight-checked when plotting is requested.

```bash
test -e /software/HapHiC/utils/juicer
test -e /software/HapHiC/haphic
/path/to/phase-env/bin/python -c 'import portion'
```

### Stage III: LTR_FINDER_parallel, BUSCO data and KAT ABI

The **LTR_FINDER_parallel wrapper** may be installed outside Conda. Provide `--ltr-finder-parallel` with the executable path or its containing directory; ensure its own underlying binaries and libraries work on the compute node. GenomeTools `gt` and LTR_retriever plus their supporting tools must also be usable. Verify that the installed LTR_retriever actually produces a nonempty `.LAI` report for your run—AHLH does not fabricate LAI when it is absent.

The **BUSCO lineage** supplied by `--lineage` is an existing database **directory**, not a genome FASTA or an automatically installed software package. For `--offline`, prepare the actual dataset (such as `embryophyta_odb12`) ahead of time and check `dataset.cfg` at that directory on the compute node. BUSCO v6 may call BBTools/Java; AHLH makes an 80-base-per-line BUSCO-only FASTA to avoid huge-line memory pressure, but the job may still need a larger Java heap within scheduler memory limits.

KAT may need its **own Conda environment** because a particular KAT executable can be linked to an incompatible Boost version in the main evaluate environment. Supply `--kat-env /absolute/path/to/kat-env` if necessary; verify `ldd $(command -v kat)` has no missing library and that `kat comp --help` works. For KAT 2.4.1, an observed post-computation Matplotlib crash may leave a matrix despite abnormal termination. `--kat-recover-postplot` is an **opt-in** structural validation and separate plotting attempt, *not* proof that the crashed run or recovered matrix is scientifically correct.
## Installation and checks

```bash
conda env create -f environment.yml             # best-effort shared environment
conda env create -f environment.evaluate.yml    # smaller Stage III environment
```

If an environment has been moved to a new filesystem, verify its interpreter, shebangs, libraries, and container mount visibility. Start AHLH with the environment's actual Python; `--activate_env` **cannot** replace an already-running `/usr/bin/python3`.

```bash
python3 AHLH.py -h
python3 AHLH.py check --module assemble --activate_env /path/to/env
python3 AHLH.py check --module phase --activate_env /path/to/env
python3 AHLH.py check --module evaluate --activate_env /path/to/eval-env
```

`check` only checks default executable names. It cannot establish that a Flagger container sees BAM files, a BUSCO lineage is complete, KAT can plot, or sufficient memory is available. With `--kat-env`, evaluate's actual preflight checks KAT in that environment; the generic `check evaluate` still searches the main one.


## Usage

The paths below are **placeholders**; use paths visible on your compute node. Use one matched Hi-C R1/R2 pair. Do not put the stage directory itself in place of `*.review.assembly`.

### 1. Assemble

```bash
python3 AHLH.py assemble \
  --prefix Sample --hifi /data/Sample.hifi.fastq.gz \
  --hic1 /data/Sample_R1.fq.gz --hic2 /data/Sample_R2.fq.gz \
  --reference /reference/haploid_chromosomes.fa \
  --outdir /results/Sample --activate_env /path/to/ahlh-env \
  --flagger_sif /software/flaggerv1.1.0 --alpha_tsv /software/alphaTsv \
  --juicer_dir /software/juicer --threed_dna_dir /software/3d-dna \
  --juicer_tools_jar /software/juicer_tools.jar \
  --juicer_opts '-S early' --threads 40 --flagger_threads 4 --resume
```

### 2. Curate in Juicebox

Open `/results/Sample/Sample.Hapall.hic` **with** `/results/Sample/Sample.Hapall.assembly`; examine both homologs and export `/results/Sample/Sample.Hapall.review.assembly`. Manual review is required between the two CLI stages.

### 3. Phase

```bash
python3 AHLH.py phase --prefix Sample \
  --hap12_fasta /results/Sample/Sample_hap12_ragtag.correct.fasta \
  --review_assembly /results/Sample/Sample.Hapall.review.assembly \
  --hic /results/Sample/Sample.Hapall.hic \
  --hic1 /data/Sample_R1.fq.gz --hic2 /data/Sample_R2.fq.gz \
  --reference /reference/haploid_chromosomes.fa \
  --outdir /results/Sample --activate_env /path/to/ahlh-env \
  --haphic_dir /software/HapHiC --ploidy 2 --nchr 12 --threads 40 --resume
```

### 4. Evaluate

```bash
python3 AHLH.py evaluate --prefix Sample \
  --hap1-chr /results/Sample/Sample.hap1.chr.fa \
  --hap2-chr /results/Sample/Sample.hap2.chr.fa \
  --hap1-contigs /results/Sample/Sample.hap1.addCollapsed.fa \
  --hap2-contigs /results/Sample/Sample.hap2.addCollapsed.fa \
  --hifi /data/Sample.hifi.fastq.gz \
  --lineage /database/embryophyta_odb12 --offline \
  --alpha-tsv /software/alphaTsv --flagger-sif /software/flaggerv1.1.0 \
  --ltr-finder-parallel /software/LTR_FINDER_parallel/LTR_FINDER_parallel \
  --activate_env /path/to/eval-env --kat-env /path/to/kat-env \
  --outdir /results/evaluate --threads 24 --flagger_threads 4 \
  --kat-threads 8 --resume
```

Choose `--kat-recover-postplot` **only after inspecting** a KAT log confirming `KAT COMP completed.` followed by a plotting crash. This opt-in checks the matrix's shape, inputs, and then attempts plotting separately; it does not prove numerical accuracy. No Python status or accessible PNG should be interpreted as proof that the original KAT process exited normally.

## Outputs

| Output | What it represents |
|---|---|
| `Sample.hap1.addCollapsed.fa`, `Sample.hap2.addCollapsed.fa` | Stage I contigs including added proxy intervals. |
| `Sample.Hapall.hic`, `Sample.Hapall.assembly` | Paired files for initial Juicebox review. |
| `Sample.Hapall.review.assembly` | **User-exported**, curated assembly; not automatically produced by AHLH. |
| `Sample.Hapall_0.hic.FINAL.fa` | Post-Juicebox scaffold FASTA **before** reference-based chromosome naming. |
| `Sample.hapres.chr.scaffold.fa` | Chromosome sequences **plus unplaced scaffolds**; the most complete single FASTA for whole-assembly assessment/annotation. Unplaced scaffolds are not automatically assigned to haplotypes. |
| `Sample.hap1.chr.fa`, `Sample.hap2.chr.fa`, `Sample.hap12.chr.fa` | One chromosome set each, or both concatenated; combined FASTA excludes unplaced scaffolds. |
| `Sample.hap12.chr.contact_map.pdf` | Stage II final Hi-C plot, created from remapped original Hi-C reads. |
| `OUTDIR/Sample/` | Stage III Flagger summary, two contig Nx tables, two BUSCO reports, two yak QV reports, three KAT spectra-CN images/matrices, two chromosome LAI reports, logs, status and manifest. |
