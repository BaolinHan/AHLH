#!/usr/bin/env python3
# -*- coding: utf-8 -*-

# Author: Xiaofei Zeng
# Email: xiaofei_zeng@whu.edu.cn
# Created Time: 2021-10-22 11:20


import argparse
import collections

def parse_fasta(fasta):
	len_dict = collections.OrderedDict()
	with open(fasta) as f:
		for line in f:
			if not line.strip():
				continue
			if line.startswith('>'):
				ID = line.split()[0][1:]
				len_dict[ID] = 0
			else:
				len_dict[ID] += len(line.strip())
	return len_dict

def mock_agp(len_dict):
	ID_list = []
	ID_list_scaffold = []
	for ID in len_dict:
		if 'chr' in ID:
			ID_list.append(ID)
		else:
			ID_list_scaffold.append(ID)
	ID_list_sort = sorted(ID_list, key=lambda x: (int(x.split('_')[0].replace('chr', '')), x.split('_')[1]) if '_' in x else int(x.replace('chr', '')))
	for ID in ID_list_sort:
		print('{0}\t1\t{1}\t1\tW\t{0}\t1\t{1}\t+'.format(ID, len_dict[ID]))
	for ID in ID_list_scaffold:
		print('{0}\t1\t{1}\t1\tW\t{0}\t1\t{1}\t+'.format(ID, len_dict[ID]))

def main():
	parser = argparse.ArgumentParser()
	parser.add_argument('fasta', help='input fasta file')
	args = parser.parse_args()

	len_dict = parse_fasta(args.fasta)
	mock_agp(len_dict)

if __name__ == '__main__':
	main()
