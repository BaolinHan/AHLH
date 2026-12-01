#!/usr/bin/env python3

import sys

i1 = open(sys.argv[1])  # ${i}_scaf_chr_strand_corres.xls
i2 = open(sys.argv[2])  # ${i}.out_JBAT.FINAL.fa

def rev_com(seq):
	rev_com_seq = ''
	rev = {'A':'T','T':'A','C':'G','G':'C','N':'N','a':'t','t':'a','c':'g','g':'c','n':'n'}
	for i in seq[::-1]:
	    rev_com_seq += rev[i]
	return rev_com_seq

def read_fasta(fasta):
	scaf = {}     # to calculate the length of each scaffold
	name = ''
	seq= ''
	for line in fasta:
	    line=line.strip()
	    if '>' in line:
	        scaf[name] = seq
	        seq = ''
	        name = line[1:]
	    elif '>' not in line:
	        seq += line
	scaf[name] = seq
	scaf.pop('')
	return scaf

chromo = read_fasta(i2)

corres = {}
for line in i1:
	line = line.strip().split()
	corres[line[0]] = [line[1], line[2]]

for k in chromo:
	if k in corres:
		print('>'+corres[k][0])
		if corres[k][1] == "+":
			print(chromo[k])
		else:
			print(rev_com(chromo[k]))
	else:
		print('>'+k)
		print(chromo[k])
