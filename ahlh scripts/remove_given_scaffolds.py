#!/usr/bin/env python3

import sys

i1 = open(sys.argv[1])  #  fasta
i2 = open(sys.argv[2])  # list of scaffolds to be removed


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

remove_scaf = {}
for line in i2:
	line = line.strip()
	remove_scaf[line] = ''

scaf = read_fasta(i1)
for k in scaf:
	if k not in remove_scaf:
		print('>'+k)
		print(scaf[k])
