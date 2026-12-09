import re,glob,statistics as S,os
W='/resnick/scratch/jingze/ct_1209'
for s in ('m35mms','t9l62','m35zams'):
    R={}
    for a in ('1T','2C','3T'):
        d=f'{W}/{s}/{a}'; t=open(d+'/log',errors='replace').read()
        e={int(c):(float(x),float(dt)) for x,c,dt in re.findall(r'^elapsed=(\S+) cycle=(\d+) time=\S+ dt=(\S+)',t,re.M)}
        w={c-1:e[c][0]-e[c-1][0] for c in e if c-1 in e}; m=lambda a,b:S.median(w[c] for c in range(a,b+1))
        pk=0
        for f in glob.glob(d+'/*-Cuda.memspace_usage'):
            for l in open(f):
                p=l.split()
                if l[0]!='#' and len(p)>=3: pk=max(pk,float(p[2]))
        its={}
        for c,st,it,su,so in re.findall(r'^CLEAN cycle (\d+) t2s (\d) it (\d+) \(sum (\d+)\).*solves (\d+)',t,re.M):
            x=its.setdefault(int(c),[0,0,0]); x[0]+=int(it);x[1]+=int(su);x[2]+=int(so)
        z=[its[c] for c in range(30,59) if c in its]; av=[sum(q[i] for q in z)/len(z) for i in range(3)] if z else None
        R[a]=(m(10,29),m(30,58),w[0],pk,e[60][1],av,min(w[c] for c in range(30,59)),max(w[c] for c in range(30,59)))
    b=[(R['1T'][i]+R['3T'][i])/2 for i in range(4)]
    print('##',s); 
    for a,r in R.items(): print(f'{a}: 10-29 {r[0]:.4f} ({r[0]/b[0]:.3f}) | 30-58 {r[1]:.4f} ({r[1]/b[1]:.3f}) range {r[6]:.3f}-{r[7]:.3f} | cycle0 {r[2]:.2f} | peak {r[3]:.0f} ({r[3]/b[3]:.3f}) | dt60 {r[4]} | it,sum,solves per cycle {r[5]}')
    print('T drift',R['3T'][1]/R['1T'][1]-1, R['3T'][0]/R['1T'][0]-1)
