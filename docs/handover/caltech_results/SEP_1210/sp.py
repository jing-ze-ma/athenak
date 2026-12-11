import re,numpy as np
for n,d in (('t9K','runs/t9K'),('t9O','runs/t9O'),('t9C','/resnick/scratch/jingze/nf2_1210/runs/t9C'),('t9B','/resnick/scratch/jingze/nf_1210/runs/t9B')):
    L=open(d+'/log').read(); t={int(c)-32253:float(e) for e,c in re.findall(r'^elapsed=(\S+) cycle=(\d+)',L,re.M)}; I={}
    for cc,x in re.findall(r'^CLEAN cycle (\d+) t2s \d it \d+ \(sum (\d+)\)',L,re.M): I[int(cc)]=I.get(int(cc),0)+int(x)
    print(n,'s/cycle 64-119 median %.3f'%np.median([t[k]-t[k-1] for k in range(64,120)]),'iterations/cycle %.1f'%np.mean(list(I.values())),'node',re.search(r'hpc-sm-\S+',open(d+'/../../status').read() if False else '') )
