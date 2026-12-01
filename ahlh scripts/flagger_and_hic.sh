#!/bin/bash

##### 本地下载flagger
#打开docker macos程序
#docker pull mobinasri/flagger:v1.1.0 # 从网上下载镜像 需要vpn
#docker image save mobinasri/flagger:v1.1.0 | gzip > flaggerv1.1.0.tar.gz # 把下载好的镜像打包
#传到服务器上

##### build singularity executable from docker images
#singularity build --sandbox flaggerv1.1.0 docker-archive://flaggerv1.1.0.tar.gz

threads=50
for i in P-23
do
	rm -r ${i}_flagger; mkdir ${i}_flagger/
	cd ${i}_flagger/
	ln -s ../${i}.hic.hap1.purged.fasta
	ln -s ../${i}.hic.hap2.purged.fasta
	cat ${i}.hic.hap1.purged.fasta ${i}.hic.hap2.purged.fasta > ${i}.hap12.purged.fa
	samtools faidx ${i}.hap12.purged.fa
	cd -
	cat ${i}_flagger/${i}.hap12.purged.fa.fai | awk '{print $1"\t0\t"$2}' > ${i}_flagger/${i}.whole_genome.bed
	echo "{" > ${i}_flagger/${i}.annotations_path.json
	echo \"${i}.whole_genome\" : \"${PWD}/${i}_flagger/${i}.whole_genome.bed\" >> ${i}_flagger/${i}.annotations_path.json
	echo "}" >> ${i}_flagger/${i}.annotations_path.json
	echo -e """#!/bin/bash
	meryl count k=15 output ${i}_flagger/${i}.hifi.db ${i}_flagger/${i}.hap12.purged.fa
	meryl print greater-than distinct=0.9998 ${i}_flagger/${i}.hifi.db > ${i}_flagger/${i}.hifi.k15.txt
	winnowmap -W ${i}_flagger/${i}.hifi.k15.txt -ax map-pb -Y -L --eqx --cs -I8g -t $threads ${i}_flagger/${i}.hap12.purged.fa reads/${i}.hifi.fastq.gz | samtools sort -O bam -@ $threads -m 2G > ${i}_flagger/${i}.hifi.bam
	samtools index ${i}_flagger/${i}.hifi.bam
	source activate singularity
	singularity exec $li/software/flaggerv1.1.0 \
	bam2cov --bam ${i}_flagger/${i}.hifi.bam \
                  --output ${i}_flagger/${i}.coverage_file.cov.gz \
                  --annotationJson ${i}_flagger/${i}.annotations_path.json \
                  --threads $threads \
                  --baselineAnnotation ${i}.whole_genome
	rm -r ${i}_flagger/hmm_flagger_outputs
	mkdir -p ${i}_flagger/hmm_flagger_outputs
	cp $li/software/alphaTsv .
	singularity exec $li/software/flaggerv1.1.0 hmm_flagger \
	            --input ${i}_flagger/${i}.coverage_file.cov.gz \
	            --outputDir ${i}_flagger/hmm_flagger_outputs  \
	            --alphaTsv alphaTsv \
	            --labelNames Err,Dup,Hap,Col \
                --windowLen 16000 \
	            --threads $threads
    """ > ${i}.run.sh2 && chmod 755 ${i}.run.sh2
done

threads=20
####### When the "Col" proportion is too high & busco for hap1 and hap2 differ greatly:
####### add collapsed sequences to each of the haplotypes
####### only consider collapsed segments > 100kb in length
for i in P-23
do
	extract_collapsed_sequences.py ${i}.hic.hap1.purged.fasta ${i}.hic.hap2.purged.fasta ${i}_flagger/hmm_flagger_outputs/final_flagger_prediction.bed 100000 ${i}.hap1.col ${i}.hap2.col
	cat ${i}.hic.hap1.purged.fasta ${i}.hap1.col > ${i}.hap1.addCollapsed.fa
	cat ${i}.hic.hap2.purged.fasta ${i}.hap2.col > ${i}.hap2.addCollapsed.fa
	cp ${i}.hap1.addCollapsed.fa ${i}.hic.hap1.purged.fasta
	cp ${i}.hap2.addCollapsed.fa ${i}.hic.hap2.purged.fasta
done


threads=40
####### ragtag based upon the haplotype-collapsed assembly
source activate ragtag

ragtag.py correct -f 100000 -t $threads P-23.chr.scaffold.fa ${i}.hap1.addCollapsed.fa -o P-23_hap1_ragtag_correct --inter --remove-small
ragtag.py correct -f 100000 -t $threads P-23.chr.scaffold.fa ${i}.hap2.addCollapsed.fa -o P-23_hap2_ragtag_correct --inter --remove-small

ragtag.py scaffold -t $threads P-23.chr.scaffold.fa P-23_hap1_ragtag_correct/ragtag.correct.fasta -o P-23_hap1_ragtag --remove-small -f 10000
ragtag.py scaffold -t $threads P-23.chr.scaffold.fa P-23_hap2_ragtag_correct/ragtag.correct.fasta -o P-23_hap2_ragtag --remove-small -f 10000

threads=44
###### Juicer and 3d-dna pipeline for haplotype-resolved assemblies
for i in P-23
do
	cat ${i}_hap1_ragtag_correct/ragtag.correct.fasta ${i}_hap2_ragtag_correct/ragtag.correct.fasta > ${i}_hap12_ragtag.correct.fasta
	ref=${i}_hap12_ragtag.correct.fasta

	echo -e """#!/bin/bash

	agp2assembly.py ${i}_hap1_ragtag/ragtag.scaffold.agp ${i}_hap1_ragtag/${i}.H1.assembly
	agp2assembly.py ${i}_hap2_ragtag/ragtag.scaffold.agp ${i}_hap2_ragtag/${i}.H2.assembly
	01_2assemblyto1.py ${i}_hap1_ragtag/${i}.H1.assembly ${i}_hap2_ragtag/${i}.H2.assembly ${i}.Hapall.assembly

	mkdir $i
	cd $i
	mkdir scripts references fastq restriction_sites
	cp -r /hpcfile/users/92024249/lihongbo/software/juicer/CPU/common scripts/

	cd references/
	ln -fs ../../$ref .
	bwa index $ref
	generate_site_positions.py DpnII $ref $ref
	awk '{print \$1\"\\\t\"\$NF}' ${ref}_DpnII.txt > ${ref}.chrom.sizes
	cd ..
	cp references/${ref}_DpnII.txt restriction_sites/

	cd fastq
	ln -fs ../../10_tomato_hic/${i}/${i}.clean_R1.fq.gz ${i}.clean_R1.fastq.gz ### must be *_R1.fastq.gz *_R2.fastq.gz
	ln -fs ../../10_tomato_hic/${i}/${i}.clean_R2.fq.gz ${i}.clean_R2.fastq.gz ### must be *_R1.fastq.gz *_R2.fastq.gz
	cd ..

	rm -rf HIC_tmp aligned splits
	cd ..
	bash /hpcfile/users/92024249/lihongbo/software/juicer/CPU/juicer.sh -t $threads -s DpnII -g ${i} -d $PWD/${i} -D $PWD/${i} -z $PWD/${i}/references/$ref -p $PWD/${i}/references/${ref}.chrom.sizes -y $PWD/${i}/restriction_sites/${ref}_DpnII.txt

	mv $PWD/${i}/aligned/merged_nodups.txt $PWD/${i}/aligned/${i}.mnd

	/hpcfile/users/92024249/lihongbo/software/3d-dna/visualize/run-assembly-visualizer.sh -q 0 ${i}.Hapall.assembly $PWD/${i}/aligned/${i}.mnd > ${i}.hic.log 2>&1

##### After manual curation in juicebox ....

#    mock_agp_file.py $ref > ${i}/${ref}.agp
#	/hpcfile/users/92024249/lihongbo/software/HapHiC/utils/juicer post -o ${i}.Hapall_0.hic ${i}.Hapall.review.assembly ${i}/${ref}.agp $ref
#
##### Rename (perhaps reverse) scaffolds to chromosomes according to Heinz 1706 tomato reference genome
#    minimap2 -t $threads -x asm5 --eqx SLL_Heinz.fasta ${i}.Hapall_0.hic.FINAL.fa > ${i}/${i}.hic_Heinz.paf
#    pafCoordsDotPlotly.R -i ${i}/${i}.hic_Heinz.paf -o ${i}.hic_Heinz_dotplot -s -t -m 10000 -q 10000 -l -r 1,2,3,4,5,6,7,8,9,10,11,12
#
##### Haplotype-resolved genome assembly, set ploidy to 2
#    awk '\$4-\$3>4000000' ${i}/${i}.hic_Heinz.paf | awk '{print \$1,\$6,\$5}' | calc_chr_name_strand.py 2 12 | awk '{print \$1,\"chr\"\$2,\$3}' > ${i}/${i}_scaf_chr_strand_corres.xls ## ploidy 2 (haplotype-resolved)
#
#    rename_scaf_strand.py ${i}/${i}_scaf_chr_strand_corres.xls ${i}.Hapall_0.hic.FINAL.fa > ${i}.hapres.chr.scaffold.fa
#    split_hap12.py ${i}.hapres.chr.scaffold.fa ${i}.hap1.chr.fa ${i}.hap2.chr.fa
##
##### Check the name and strand of chromosomes
#	cat ${i}.hap1.chr.fa ${i}.hap2.chr.fa > ${i}.hap12.chr.fa
#    minimap2 -t $threads -x asm5 --eqx SLL_Heinz.fasta ${i}.hap12.chr.fa > ${i}/${i}.hic_Heinz.paf2
#    pafCoordsDotPlotly.R -i ${i}/${i}.hic_Heinz.paf2 -o ${i}.hic_Heinz_dotplot2 -s -t -m 10000 -q 10000 -l -r 1,2,3,4,5,6,7,8,9,10,11,12

#
##### Plot hic heatmap using haphic
#	ref=${i}.hapres.chr.scaffold.fa
#
#	source activate haphic
#	### (1) Align Hi-C data to the assembly, remove PCR duplicates and filter out secondary and supplementary alignments
#    bwa index \$ref
#    bwa mem -5SP -t $threads \$ref 10_tomato_hic/${i}/${i}.clean_R1.fq.gz 10_tomato_hic/${i}/${i}.clean_R2.fq.gz | samblaster | samtools view - -@ $threads -S -h -b -F 3340 -o ${i}.HiC.bam

	""" > ${i}.runHiC.sh1 && chmod 755 ${i}.runHiC.sh1
done

rm runHiC.sh1
for i in P-23
do
    echo  -e "./${i}.runHiC.sh1" >> runHiC.sh1
done
chmod 755 runHiC.sh1
cat ./runHiC.sh1 | parallel -j 3 -u

#for i in P-23
#do
#    source activate haphic
#	ref=${i}.hapres.chr.scaffold.fa
#    mock_agp_file.py $ref > ${i}/${ref}.agp
#    haphic plot ${i}/${ref}.agp ${i}.HiC.bam --specified_scaffolds chr1_1,chr1_2,chr2_1,chr2_2,chr3_1,chr3_2,chr4_1,chr4_2,chr5_1,chr5_2,chr6_1,chr6_2,chr7_1,chr7_2,chr8_1,chr8_2,chr9_1,chr9_2,chr10_1,chr10_2,chr11_1,chr11_2,chr12_1,chr12_2 --bin_size 500 --min_len 10 --normalization KR --threads $threads && mv contact_map.pdf ${i}.hap12.hic.contact_map.pdf && mv contact_matrix.pkl ${i}.contact_matrix.pkl ### log10 normalization, bin 500kb, only display scaffolds > 10Mbp
#done
#
#cp *.hap1.chr.fa *.hap2.chr.fa *.hap12.chr.fa *.hapres.chr.scaffold.fa results/
#rm */aligned/*sam */aligned/*txt */aligned/*mnd */splits/*sam */splits/*txt


