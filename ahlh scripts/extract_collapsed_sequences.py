#!/usr/bin/env python3

import sys

i1 = open(sys.argv[1])  # hap1 fasta chr*_1 h1tg*
i2 = open(sys.argv[2])  # hap2 fasta chr*_2 h2tg*
i3 = open(sys.argv[3])  # flagger output
length = int(sys.argv[4]) # length threshold
o1 = open(sys.argv[5], 'w')  # output for hap1 fasta chr*_1 h1tg*
o2 = open(sys.argv[6], 'w')  # output for hap2 fasta chr*_2 h2tg*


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

fa1 = read_fasta(i1)
fa2 = read_fasta(i2)

for line in i3:
	line = line.strip().split()
	if line[3] == 'Col' and (int(line[2]) - int(line[1]) + 1) > length:
		if ('_1' in line[0] and 'h1tg' not in line[0] and 'h2tg' not in line[0]) or 'h1tg' in line[0]:
			o2.write('>%s\n' % (line[0]+'~'+line[1]+'~'+line[2]))
			o2.write('%s\n' % (fa1[line[0]][int(line[1]): int(line[2])]))
		elif ('_2' in line[0] and 'h2tg' not in line[0] and 'h1tg' not in line[0]) or 'h2tg' in line[0]:
			o1.write('>%s\n' % (line[0]+'~'+line[1]+'~'+line[2]))
			o1.write('%s\n' % (fa2[line[0]][int(line[1]): int(line[2])]))

