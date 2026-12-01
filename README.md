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
- [Installation and checks](#-installation-and-checks)
- [Workflow design](#-workflow-design)
- [Usage](#-usage)
  - [1. Assemble](#1-assemble)
  - [2. Curate in Juicebox](#2-curate-in-juicebox)
  - [3. Phase](#3-phase)
  - [4. Evaluate](#4-evaluate)
- [Outputs](#-outputs)

## Requirements

AHLH requires **Linux and Python ≥3.8**; Python 3.11 is recommended for Stage III. Reserve compute-node CPU, RAM, disk, and Java heap according to genome size and Hi-C/HiFi depth. **External software is not bundled with `AHLH.py`.** The Conda YAML files in the parent directory are best-effort specifications rather than tested lockfiles; install and validate each package on the target cluster. Use **`conda`** (no `mamba` requirement).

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
