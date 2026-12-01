#!/usr/bin/env python

import sys

f1 = open(sys.argv[1])  # fasta to be breaked
f2 = open(sys.argv[2])  # breaking.config
f3 = open(sys.argv[3],'w')

dic, k, v = {}, '', []
for i in f1:
	i = i.strip()
	if i.startswith('>'):
		dic[k] = "".join(v)
		k = i[1:]
		v = []
	else:
		v.append(i)
dic[k] = "".join(v)
dic.pop('')

for i in f2:
	i = i.strip().split()
	fa = dic[i[0]]
	for a in range(1,len(i)-1):
		if int(i[a+1]) != -1:
			name = i[0]+'_'+str(a)
			dic[name] = fa[int(i[a]):int(i[a+1])]
		elif int(i[a+1]) == -1:
			name = i[0]+'_'+str(a)
			dic[name] = fa[int(i[a]):int(i[a+1])]+fa[int(i[a+1])]
	del dic[i[0]]

for i in dic:
	f3.write('>{0}\n{1}\n'.format(i,dic[i]))

f1.close
f2.close
