#!/bin/bash

threads=24

####### reads directory
#mkdir reads
#cd reads
#for i in ZL-34 # P-14  P-23  Q-39  XH-5   KM-15    DM-68 # DM-54 DX-6 ML-18
#do
#   ln -s /public/agis/it_group/lihongbo/work/15_hifi_assembly/18_tomato_hifi/${i}/${i}.*fastq.gz .
#   ln -s /public/agis/it_group/lihongbo/database/reseq_4_submitNCBI/${i}.*fq.gz .
#done

for i in DM-68 # ZL-34 # P-14  P-23  Q-39  XH-5   KM-15    DM-68 # DM-54 DX-6 ML-18
do
    echo -e """#!/bin/bash

#    rm -r ${i} ; mkdir ${i}
#   
#    hifiasm -l 3 -t $threads --h1 10_tomato_hic/${i}/${i}.clean_R1.fq.gz --h2 10_tomato_hic/${i}/${i}.clean_R2.fq.gz 18_tomato_hifi/${i}/${i}.hifi.fastq.gz -o ${i}/${i} ## --primary is not default, -l0 is not the default (so the default is to purge automatically)
#
#	awk '/^S/{print \">\"\$2;print \$3}' ${i}/${i}.hic.hap1.p_ctg.gfa > ${i}/${i}.hic.hap1.p_ctg.fasta
#	awk '/^S/{print \">\"\$2;print \$3}' ${i}/${i}.hic.hap2.p_ctg.gfa > ${i}/${i}.hic.hap2.p_ctg.fasta
#

   ####### purge haplotigs
#for h in hap1 hap2
#do
##   minimap2 -t $threads -x map-hifi ${i}/${i}.hic.\${h}.p_ctg.fasta 18_tomato_hifi/${i}/${i}.hifi.fastq.gz > ${i}/${i}_\${h}_aln.paf
##   pbcstat -O ${i} ${i}/${i}_\${h}_aln.paf && mv ${i}/PB.base.cov ${i}/${i}_\${h}_PB.base.cov && mv ${i}/PB.stat ${i}/${i}_\${h}_PB.stat
##   calcuts ${i}/${i}_\${h}_PB.stat > ${i}/${i}_\${h}_cutoffs 2> ${i}/${i}_\${h}_calcults.log
##   split_fa ${i}/${i}.hic.\${h}.p_ctg.fasta > ${i}/${i}_\${h}_split.fa
##   minimap2 -xasm5 -DP -t $threads ${i}/${i}_\${h}_split.fa ${i}/${i}_\${h}_split.fa > ${i}/${i}_\${h}_split_self_aln.paf
#   purge_dups -f 0.2 -2 -T ${i}/${i}_\${h}_cutoffs -c ${i}/${i}_\${h}_PB.base.cov ${i}/${i}_\${h}_split_self_aln.paf > ${i}/${i}_\${h}_dups.bed
#   get_seqs -e -s -p ${i}_\${h} ${i}/${i}_\${h}_dups.bed ${i}/${i}.hic.\${h}.p_ctg.fasta ## 加上-e 参数不去掉contig中间的序列(可能重复去不干净，那就不能加)， -s 打断contig中间的重复，不要产生N
#   mv ${i}_\${h}.purged.fa ${i}/${i}.hic.\${h}.purged.fasta
#	cp ${i}/${i}.hic.\${h}.purged.fasta ${i}.hic.\${h}.purged.fasta
#done

	""" > ${i}.run.sh && chmod 755 ${i}.run.sh

done

rm hetero.sh
for i in DM-68 #ZL-34 # P-14  P-23  Q-39  XH-5   KM-15    DM-68 # DM-54 DX-6 ML-18
do
    echo -e "./${i}.run.sh" >> hetero.sh
done
chmod 755 hetero.sh
cat ./hetero.sh | parallel -j 1 -u

