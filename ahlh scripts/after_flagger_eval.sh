#!/bin/bash

threads=24

####### Re-run flagger to evaluate the correctness
threads=50
for i in P-23
do
	rm -r ${i}_flagger; mkdir ${i}_flagger/
	cd ${i}_flagger/
	ln -s ../${i}.hap1.chr.fa
	ln -s ../${i}.hap2.chr.fa
	cat ${i}.hap1.chr.fa ${i}.hap2.chr.fa > ${i}.hap12.purged.fa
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
	cp ${i}_flagger/hmm_flagger_outputs/prediction_summary_final.tsv ../32_10_phased_genome/results/${i}_flagger.stat
    """ > ${i}.run.sh2 && chmod 755 ${i}.run.sh2
   # sbatch -J ${i}_hifi2 -p amd -N 1 --ntasks-per-node=$threads -e %x.err -o %x.out "./${i}.run.sh2"
done


##### QV 可以grep h1tg h2tg分别看两套的结果
##### LAI 是两套分别跑看结果


####### reads directory
#mkdir reads
#cd reads
#for i in ZL-34 # P-14  P-23  Q-39  XH-5   KM-15    DM-68 # DM-54 DX-6 ML-18
#do
#   ln -s /public/agis/it_group/lihongbo/work/15_hifi_assembly/8_tomato_hifi_new/${i}/${i}.*fastq.gz .
#   ln -s /public/agis/it_group/lihongbo/database/reseq_4_submitNCBI/${i}.*fq.gz .
#done

for i in P-23 #DM-68 # ZL-34 # P-14  P-23  Q-39  XH-5   KM-15    DM-68 # DM-54 DX-6 ML-18
do

    echo -e """#!/bin/bash

for h in hap1 hap2
do
   seq_nx.pl ${i}.hic.\${h}.purged.fasta > ${i}.hic.\${h}.purged.fasta.nx
done

   source activate kat

    kat comp -o ${i}/${i}_hap1_purged -t $threads -m 31 -h 8_tomato_hifi_new/${i}/${i}.hifi.fastq.gz  ${i}.hic.hap1.purged.fasta 
    kat comp -o ${i}/${i}_hap2_purged -t $threads -m 31 -h 8_tomato_hifi_new/${i}/${i}.hifi.fastq.gz  ${i}.hic.hap2.purged.fasta 

   cat ${i}.hic.hap1.purged.fasta ${i}.hic.hap2.purged.fasta > ${i}.hic.hap12.purged.fasta
    kat comp -o ${i}/${i}_hap12_purged -t $threads -m 31 -h 8_tomato_hifi_new/${i}/${i}.hifi.fastq.gz  ${i}.hic.hap12.purged.fasta

    source activate busco

	busco -i ${i}.hic.hap1.purged.fasta -l /hpcfile/users/92024249/lihongbo/database/embryophyta_odb12 -o ${i}_hap1_purged_busco -m geno -c $threads --offline -f
    busco -i ${i}.hic.hap2.purged.fasta -l /hpcfile/users/92024249/lihongbo/database/embryophyta_odb12 -o ${i}_hap2_purged_busco -m geno -c $threads --offline -f

	""" > ${i}.run.sh && chmod 755 ${i}.run.sh

done

rm hetero.sh
for i in P-23 #DM-68 #ZL-34 # P-14  P-23  Q-39  XH-5   KM-15    DM-68 # DM-54 DX-6 ML-18
do
    echo -e "./${i}.run.sh" >> hetero.sh
done
chmod 755 hetero.sh
cat ./hetero.sh | parallel -j 1 -u


threads=30
### only hifi
for i in P-23 #DM-68 #ZL-34 #XH-5 JL-7 Q-39 XH-9 KM-6 DM-68 Q-12 KM-15
do
    echo -e """#!/bin/bash
    yak count -b37 -t${threads} -o ${i}.hifi.yak reads/${i}.hifi.fastq.gz

    yak qv -t${threads} -p -K3.2g -l100k ${i}.hifi.yak ${i}.hic.hap12.purged.fasta > ${i}_yak_hifi.qv && rm ${i}.hifi.yak

    yak count -b37 -t${threads} -o ${i}.NGS.yak <(zcat reads/${i}.*_clean.fq.gz) <(zcat reads/${i}.*_clean.fq.gz)

    yak qv -t${threads} -p -K3.2g -l100k ${i}.NGS.yak ${i}.hic.hap12.purged.fasta > ${i}_yak_NGS.qv && rm ${i}.NGS.yak
    """ > ${i}.yak.sh && chmod 755 ${i}.yak.sh
done

rm runyak.sh
for i in P-23 #DM-68 #ZL-34 #XH-5 JL-7 Q-39 XH-9 KM-6 DM-68 Q-12 KM-15
do
    echo -e "./${i}.yak.sh" >> runyak.sh
done
chmod 755 runyak.sh
cat ./runyak.sh | parallel -j 1 -u

for i in P-23 #DM-68 ZL-34 #XH-5 JL-7 Q-39 XH-9 KM-6 DM-68 Q-12 KM-15
do
    for h in hap1 hap2
    do
    echo -e """#!/bin/bash
    ### LAI
    source activate LTR_retriever
    gt suffixerator -db ${i}.${h}.chr.fa -indexname ${i}.${h} -tis -suf -lcp -des -ssp -sds -dna
    gt ltrharvest -index ${i}.${h} -minlenltr 100 -maxlenltr 7000 -mintsd 4 -maxtsd 6 -motif TGCA -motifmis 1 -similar 85 -vic 10 -seed 20 -seqids yes > ${i}.${h}.harvest.scn
    /hpcfile/users/92024249/lihongbo/software/LTR_FINDER_parallel/LTR_FINDER_parallel -seq ${i}.${h}.chr.fa -threads $threads -harvest_out -size 1000000 -time 300
    cat ${i}.${h}.harvest.scn ${i}*${h}.*finder.combine.scn > ${i}.${h}.rawLTR.scn # && rm ${i}.${h}.harvest.scn ${i}*${h}.*finder.combine.scn
    /hpcfile/users/92024249/lihongbo/software/LTR_retriever/LTR_retriever -genome ${i}.${h}.chr.fa -inharvest ${i}.${h}.rawLTR.scn -threads $threads
    cp *.LAI results/ && rm ${i}.${h}.chr.fa.retriever* ${i}.${h}.chr.fa.out* ${i}.${h}.chr.fa.pass* ${i}.${h}.chr.fa.LTRlib* ${i}.${h}.chr.fa.*LTR* ${i}.${h}.suf ${i}.${h}.llv ${i}.${h}.chr.fa.masked
    """ > ${i}.${h}.lai.sh && chmod 755 ${i}.${h}.lai.sh
    done
done


rm runlai.sh
for i in P-23 #DM-68 ZL-34 #KM-6 DM-68 Q-12 KM-15 XH-5 JL-7 Q-39 XH-9 KM-6 DM-68 Q-12 KM-15
do
    echo -e "./${i}.hap1.lai.sh" >> runlai.sh
    echo -e "./${i}.hap2.lai.sh" >> runlai.sh
done
chmod 755 runlai.sh
cat ./runlai.sh | parallel -j 3 -u

