#!/bin/bash

#### running two genomes in parallel will use 48 threads
threads=24
qual=10
for i in ZL-34 DM-68
do
	ref=${i}.hap1.chr.fa
	echo -e """#!/bin/bash
    ln -sf results/${i}.hap1.chr.fa
    ln -sf results/${i}.hap2.chr.fa
	
	samtools faidx $ref
	gatk CreateSequenceDictionary -R ${ref} -O ${ref}.dict
	bwa index ${ref}
	
	##### hap1 hap2 variants
	nucmer --mum -l 1000 -c 200 -g 200 -t ${threads} -p ${i}_nucmer $ref ${i}.hap2.chr.fa
	show-snps -HClrT ${i}_nucmer.delta > ${i}_nucmer.snps
	my-mummer-2-vcf.py -s ${i}_nucmer.snps --reference $ref -t SNP --output-header > ${i}.nucmer.vcf
	01_add_GT.py ${i}.nucmer.vcf ${i}.nucmer.gt.vcf
	sed -i "s/Sample/${i}/g" ${i}.nucmer.gt.vcf
	
	#### Hifi phased variants
	minimap2 -R \"@RG\\\tID:${i}\\\tSM:${i}\\\tPL:HiFi\\\tPU:hap1\" --secondary=no -t $threads -ax map-hifi $ref 18_tomato_hifi/${i}/${i}.hifi.fastq.gz | samtools sort -O bam -@ $threads > ${i}.hifi.sort.bam
	samtools index ${i}.hifi.sort.bam

    ##### Hi-C phased variants
    bwa mem -t ${threads} -R \"@RG\\\tID:${i}\\\tSM:${i}\\\tPL:HiC\\\tPU:hap1\" $ref 10_tomato_hic/${i}/${i}.clean_R1.fq.gz 10_tomato_hic/${i}/${i}.clean_R2.fq.gz | samtools sort -O bam -@ $threads -m 2G > ${i}.hic.sort.bam
    gatk MarkDuplicates --java-options \"-Xmx20G -XX:ParallelGCThreads=$threads\" -I ${i}.hic.sort.bam -O ${i}.hic.sort.markdup.bam -M ${i}.hic.sort.markdup.txt && rm ${i}.hic.sort.bam
    samtools index ${i}.hic.sort.markdup.bam

	## run in parallel hifi (parallel)
	DP=\`samtools depth -a ${i}.hifi.sort.bam | awk '{i+=\$3}END{print i/NR}'\`
	echo $i hifi \$DP
    cut -f 1 ${ref}.fai | while read chr
    do
        bcftools mpileup -r \$chr -X pacbio-ccs -a FORMAT/SP --threads 1 -Ou -q 5 -Q 5 -f $ref ${i}.hifi.sort.bam | bcftools call -mv | bcftools view -v snps --threads 1 -m2 -M2 -e \"QUAL < $qual || MQ < $qual || DP < 3 || DP>3*\$DP || MQBZ < -(3.5+4*DP/QUAL) || RPBZ > (3+3*DP/QUAL) || RPBZ < -(3+3*DP/QUAL) || FORMAT/SP > (40+DP/2) || SCBZ > (2.5+DP/30)\" | bcftools norm --threads 1 -f $ref -c x -D | bgzip -f > ${i}.hifi.\${chr}.filter.vcf.gz &
	done

    #### run in parallel hic (parallel)
    DP=\`samtools depth -a ${i}.hic.sort.markdup.bam | awk '{i+=\$3}END{print i/NR}'\`
    echo $i hic \$DP
    cut -f 1 ${ref}.fai | while read chr
    do
        bcftools mpileup -r \$chr -a FORMAT/SP --threads 1 -Ou -q 5 -Q 5 -f $ref ${i}.hic.sort.markdup.bam | bcftools call -mv | bcftools view -v snps --threads 1 -m2 -M2 -e \"QUAL < $qual || MQ < $qual || DP < 3 || DP>3*\$DP || MQBZ < -(3.5+4*DP/QUAL) || RPBZ > (3+3*DP/QUAL) || RPBZ < -(3+3*DP/QUAL) || FORMAT/SP > (40+DP/2) || SCBZ > (2.5+DP/30)\" | bcftools norm --threads 1 -f $ref -c x -D | bgzip -f > ${i}.hic.\${chr}.filter.vcf.gz &
    done

	##### concat vcfs
	bcftools concat --threads $threads ${i}.hifi.*.filter.vcf.gz | bgzip -f > ${i}.hifi.filter.vcf.gz && rm ${i}.hifi.*.filter.vcf.gz
    bcftools concat --threads $threads ${i}.hic.*.filter.vcf.gz | bgzip -f > ${i}.hic.filter.vcf.gz && rm ${i}.hic.*.filter.vcf.gz
	tabix -f -p vcf ${i}.hifi.filter.vcf.gz
    tabix -f -p vcf ${i}.hic.filter.vcf.gz

    #### whatshap to estimate switch error (parallel)
    source activate whatshap
    cut -f 1 ${ref}.fai | while read chr
    do
        whatshap phase --chromosome \$chr --ignore-read-groups -o ${i}.hifi.\${chr}.filter.phased.vcf --reference=$ref ${i}.hifi.filter.vcf.gz ${i}.hifi.sort.bam &
        whatshap phase --chromosome \$chr --ignore-read-groups -o ${i}.hic.\${chr}.filter.phased.vcf --reference=$ref ${i}.hic.filter.vcf.gz ${i}.hic.sort.markdup.bam &
    done

    ##### concat vcfs and estimate switch error
#   bcftools concat --threads $threads ${i}.hifi.*.filter.phased.vcf | egrep '#|PS' | bgzip -f > ${i}.hifi.filter.phased.vcf.gz && rm ${i}.hifi.*.filter.phased.vcf
#   bcftools concat --threads $threads ${i}.hic.*.filter.phased.vcf | egrep '#|PS' | bgzip -f > ${i}.hic.filter.phased.vcf.gz && rm ${i}.hic.*.filter.phased.vcf
#   tabix -f -p vcf ${i}.hifi.filter.phased.vcf.gz
#   tabix -f -p vcf ${i}.hic.filter.phased.vcf.gz
#
#   bcftools isec ${i}.hifi.filter.phased.vcf.gz ${i}.hic.filter.phased.vcf.gz -p ${i}_hifi_hic_variants
#   sed 's/default/hap1/g' ${i}_hifi_hic_variants/0002.vcf > ${i}.0002.vcf
#	source activate whatshap
#   whatshap compare ${i}.0002.vcf ${i}.nucmer.gt.vcf > ${i}_switch_error.txt

	""" > ${i}.switcherror.sh && chmod 755 ${i}.switcherror.sh
done

rm runSwitcherror.sh
for i in ZL-34 DM-68 #Q-39 XH-5 KM-15 DM-68 # P-23 DM-54  DX-6  ML-18 P-14
do
    echo  -e "./${i}.switcherror.sh" >> runSwitcherror.sh
done
chmod 755 runSwitcherror.sh
cat ./runSwitcherror.sh | parallel -j 2 -u

cp *_switch_error.txt results/
