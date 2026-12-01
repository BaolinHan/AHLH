#!/usr/bin/env python
# -*- encoding: utf-8 -*-
'''
@File    :   01_add_GT.py
@Time    :   2022/01/12 01:36:57
@Author  :   Lin Cheng 
@Version :   1.0
@Contact :   chenglin20170390@163.com
@License :   (C)Copyright 2019-2020, CAAS ShenZhen
@Desc    :   None
'''

import datetime, sys
# here put the import lib
print('***********************************************************')
print('Start Time:	'+ str(datetime.datetime.now()))
print('***********************************************************')

infile=sys.argv[1]
outfile=sys.argv[2]
f_in=open(infile,'r')
f_out=open(outfile,'w')
header=["#CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT","Sample"]
for line in f_in:
    if line.startswith('##'):
        f_out.write(line)
    elif line.startswith('#CHROM'):
         header_f=line.strip().split('\t')
         print(header_f)
         #idx_all=header_f.index('FORMST')
         #for i in range (idx_all+2, len(header_f)):
             #header.append(header_f[i])
         out_line='\t'.join(header)+'\n'
         #print(out_line)
         f_out.write(out_line)
    else:
        in_line=line.strip().split("\t")
        out_line=[]
        out_line.extend([in_line[0]])    #ref
        out_line.extend([in_line[1]])    #pos
        out_line.extend('.')    #id
        out_line.extend([in_line[3]])   #REF or alt
        out_line.extend([in_line[4]])   #ref or alt
        out_line.append('30')    #QUAL
        out_line.append('PASS')    #filter
        out_line.append('.')    #info
        out_line.append('GT')    #DT
        out_line.append('0|1')
        out_line='\t'.join(out_line) + '\n'
        f_out.write(out_line)

f_in.close()
f_out.close()
print('***********************************************************')
print('Stop Time:	'+ str(datetime.datetime.now()))
print('***********************************************************')
