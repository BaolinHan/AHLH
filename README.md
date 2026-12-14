# AHLH

**AHLH** is a Python-driven workflow for exploring potentially collapsed regions in low-heterozygosity, haplotype-resolved genome assemblies. It connects HiFi and Hi-C assembly, coverage-based candidate detection, reference-guided scaffolding, manual Juicebox curation, and post-assembly assessment through a single entry point: `AHLH.py`.

AHLH exposes four subcommands:

- **`AHLH.py assemble`** — build two HiFi/Hi-C contig sets; use Flagger to identify candidate collapsed (`Col`) intervals; insert *proxy copies* into the putatively missing haplotype; scaffold and prepare a paired `.hic`/`.assembly` for Juicebox.
- **`AHLH.py phase`** — apply a manually curated `.review.assembly`; build chromosome-scale scaffolds, name and orient them relative to a haploid reference, and generate a final Hi-C contact map.
- **`AHLH.py evaluate`** — run Flagger reassessment, contig Nx, KAT spectra-CN, BUSCO, HiFi-k-mer QV, and chromosome LAI.
- **`AHLH.py check`** — inspect executable availability for a selected stage; it is **not** a container, dataset, ABI, or end-to-end validator.


## Installation and checks

### Download Conda YAML files and create the conda environment

```bash
wget https://raw.githubusercontent.com/BaolinHan/AHLH/main/environment.yml 
conda env create -f environment.yml             # best-effort shared environment
wget https://raw.githubusercontent.com/BaolinHan/AHLH/main/environment.evaluate.yml 
conda env create -f environment.evaluate.yml    # smaller Stage III environment
wget https://raw.githubusercontent.com/BaolinHan/AHLH/main/environment.kat.yml 
conda env create -f environment.kat.yml         # smaller Stage III environment for kat
wget https://raw.githubusercontent.com/BaolinHan/AHLH/main/environment.switch.yml 
conda env create -f environment.switch.yml      # smaller Stage III environment for switch_error
```

### External software and resources beyond the Conda YAML files

After setting up the conda environment, you still need to download and install additional software for `AHLH.py` to run properly.

#### Flagger

```bash
wget https://raw.githubusercontent.com/BaolinHan/AHLH/main/flaggerv1.1.0.tar.gz
singularity build --sandbox flaggerv1.1.0 docker-archive://flaggerv1.1.0.tar.gz
```

#### Juicer, juicer_tools.jar and 3D-DNA

```bash
wget https://github.com/aidenlab/juicer/archive/refs/tags/1.6.tar.gz
tar -xvf 1.6.tar.gz && mv juicer-1.6/ juicer/
git clone https://github.com/aidenlab/3d-dna.git
```

#### HapHiC

```bash
git clone https://github.com/zengxiaofei/HapHiC.git
conda env create -f HapHiC/conda_env/environment_py310.yml
cd HapHiC/ && echo -e "export PATH=\$PATH:$PWD/" >> ~/.bashrc
wget https://github.com/GregoryFaust/samblaster/releases/download/v.0.1.26/samblaster-v.0.1.26.tar.gz
tar -xvf samblaster-v.0.1.26.tar.gz
cd samblaster-v.0.1.26 && make
echo -e "export PATH=\$PATH:$PWD/" >> ~/.bashrc
```

#### LTR_retriever

```bash
wget https://raw.githubusercontent.com/oushujun/LTR_retriever/main/LTR_retriever.yml
conda env create -f LTR_retriever.yml
git clone https://github.com/oushujun/LTR_FINDER_parallel.git
wget https://genometools.org/pub/binary_distributions/gt-1.6.2-Linux_x86_64-64bit-complete.tar.gz
tar -xvf gt-1.6.2-Linux_x86_64-64bit-complete.tar.gz
cd gt-1.6.2-Linux_x86_64-64bit-complete/bin && echo -e "export PATH=\$PATH:$PWD/" >> ~/.bashrc && cd ../
git clone https://github.com/oushujun/LTR_retriever.git
cd LTR_retriever && echo -e "export PATH=\$PATH:$PWD/" >> ~/.bashrc
```

### Check whether the conda environment is working properly

```bash
python3 AHLH.py check --module assemble --activate_env /path/to/env
python3 AHLH.py check --module phase --activate_env /path/to/env
python3 AHLH.py check --module evaluate --activate_env /path/to/eval-env
```

Before the AHLH workflow starts, the program performs a pre-check to verify that all dependencies are available before officially beginning execution, using Stage III as an example.

```bash
    Checking switch-consistency tools in: /hpchdd/users/92024249/miniconda3/envs/ahlh-switch
    [OK]      samtools: /hpchdd/users/92024249/miniconda3/envs/ahlh-switch/bin/samtools
    [OK]      minimap2: /hpchdd/users/92024249/miniconda3/envs/ahlh-switch/bin/minimap2
    [OK]      bwa: /hpchdd/users/92024249/miniconda3/envs/ahlh-switch/bin/bwa
    [OK]      gatk: /hpchdd/users/92024249/miniconda3/envs/ahlh-switch/bin/gatk
    [OK]      nucmer: /hpchdd/users/92024249/miniconda3/envs/ahlh-switch/bin/nucmer
    [OK]      show-snps: /hpchdd/users/92024249/miniconda3/envs/ahlh-switch/bin/show-snps
    [OK]      bcftools: /hpchdd/users/92024249/miniconda3/envs/ahlh-switch/bin/bcftools
    [OK]      whatshap: /hpchdd/users/92024249/miniconda3/envs/ahlh-switch/bin/whatshap
    [OK]      /hpchdd/users/92024249/lihongbo/software/LTR_FINDER_parallel/LTR_FINDER_parallel: /hpchdd/users/92024249/lihongbo/software/LTR_FINDER_parallel/LTR_FINDER_parallel
    [OK]      LTR_retriever: /hpchdd/users/92024249/miniconda3/envs/ahlh-evaluate/bin/LTR_retriever
    [OK]      busco: /hpchdd/users/92024249/miniconda3/envs/ahlh-evaluate/bin/busco
    [OK]      gt: /hpchdd/users/92024249/miniconda3/envs/ahlh-evaluate/bin/gt
    [OK]      meryl: /hpchdd/users/92024249/miniconda3/envs/ahlh-evaluate/bin/meryl
    [OK]      samtools: /hpchdd/users/92024249/miniconda3/envs/ahlh-evaluate/bin/samtools
    [OK]      singularity: /hpchdd/users/92024249/miniconda3/envs/ahlh-evaluate/bin/singularity
    [OK]      winnowmap: /hpchdd/users/92024249/miniconda3/envs/ahlh-evaluate/bin/winnowmap
    [OK]      yak: /hpchdd/users/92024249/miniconda3/envs/ahlh-evaluate/bin/yak
    Checking KAT in separate environment: /hpchdd/users/92024249/miniconda3/envs/kat
    [OK]      kat: /hpchdd/users/92024249/miniconda3/envs/kat/bin/kat
```

## Usage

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
