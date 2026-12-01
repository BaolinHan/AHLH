#!/usr/bin/env python3

import sys

i1 = open(sys.argv[1])  # merged hap1/2, must be format like chr1_1 chr3_2
o1 = open(sys.argv[2], 'w') # hap1
o2 = open(sys.argv[3], 'w') # hap2

def read_fasta(fasta):
	scaf = {}	 # to calculate the length of each scaffold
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

scaf = read_fasta(i1)
for k in scaf:
	if 'chr' in k:
		if '_1' in k:
			o1.write('>%s\n' % k)
			o1.write('%s\n' % scaf[k])
		elif '_2' in k:
			o2.write('>%s\n' % k)
			o2.write('%s\n' % scaf[k])

