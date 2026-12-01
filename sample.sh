#!/bin/bash

python3 AHLH.py assemble \
    --prefix  Sample \
    --hifi path/to/Sample.hifi.fastq.gz \
    --hic1 path/to/Sample.clean_R1.fq.gz \
    --hic2 path/to/Sample.clean_R2.fq.gz \
    --reference path/to/reference/Sample.chr.scaffold.fa \
    --outdir . --activate_env ahlh \
    --flagger_sif path/to/software/flaggerv1.1.0 \
    --alpha_tsv path/to/software/alphaTsv \
    --juicer_dir path/to/software/juicer \
    --threed_dna_dir path/to/software/3d-dna \
    --juicer_tools_jar path/to/juicer_tools.jar \
    --juicer_opts '-S early' \
    --flagger_threads 4 --threads 40 --resume

python3 AHLH.py phase \
    --prefix Sample \
    --hap12_fasta path/to/Sample_hap12_ragtag.correct.fasta \
    --review_assembly path/to/Sample.Hapall.review.assembly \
    --hic path/to/Sample.Hapall.hic\
    --hic1 path/to/Sample.clean_R1.fq.gz \
    --hic2 path/to/Sample.clean_R2.fq.gz \
    --reference path/to/Sample.reference.fasta \
    --ploidy 2 --nchr 12 --threads 40 \
    --activate_env ahlh \
    --haphic_dir path/to/software/HapHiC \
    --resume


python3 AHLH.py evaluate --prefix Sample \
    --hap1-chr path/to/Sample.hap1.chr.fa \
    --hap2-chr path/to/Sample.hap2.chr.fa \
    --hap1-contigs path/to/Sample.hap1.addCollapsed.fa \
    --hap2-contigs path/to/Sample.hap2.addCollapsed.fa \
    --hifi path/to/Sample.hifi.fastq.gz \
    --lineage path/to/database/embryophyta_odb12 \
    --alpha-tsv path/to/software/alphaTsv \
    --flagger-sif path/to/software/flaggerv1.1.0 \
    --ltr-finder-parallel path/to/software/LTR_FINDER_parallel \
    --threads 40 --flagger_threads 4 --offline \
    --activate_env ahlh-evaluate --kat-env kat --kat-threads 16 --kat-max-hours 24 \
    --resume --kat-recover-postplot
