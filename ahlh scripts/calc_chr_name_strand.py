#!/usr/bin/env python3

import sys

i1 = sys.stdin # paf
ploidy = int(sys.argv[1]) # 1 or 2, monoploid or haplotype-resolved
chr_num = int(sys.argv[2]) # base number of chromosome (haploid genome)

d = {}
n = 1
for line in i1:
	line = line.strip().split()
	if n <= (chr_num * ploidy):
		if line[0] not in d:
			d[line[0]] = []
			d[line[0]].append(line[1]+line[2])
			n += 1
		else:
			d[line[0]].append(line[1]+line[2])

d2 = {}
for k in d:
	strand = {'+':0, '-':0}
	chr_name = d[k][0][0:-1]
	for j in d[k]:
		if j[-1] == '+':
			strand['+'] += 1
		else:
			strand['-'] += 1
	if strand['+'] >= strand['-']:
		d2[k] = [chr_name, '+']
	else:
		d2[k] = [chr_name, '-']

d2_sort = dict(sorted(d2.items(), key=lambda item: item[1]))
if ploidy == 1:
	for k in d2_sort:
		print(k, d2[k][0], d2[k][1], sep='\t')
elif ploidy == 2:
	n = 0
	for k in d2_sort:
		if n % 2== 0:
			print(k, d2[k][0]+'_1', d2[k][1], sep='\t')
			n += 1
		elif n % 2 == 1:
			print(k, d2[k][0]+'_2', d2[k][1], sep='\t')
			n += 1

