import re,numpy as np
F='/resnick/scratch/jingze/fsd2long_1210/runs/'; R=lambda d:np.vstack([[[float(v) for v in l.split()] for l in open(p+'/t9l62.user.hst') if l[0]!='#'] for p in d])
A=R(['runs/t9B','runs/t9BL'])
for nm,d in (('fsd1',[F+'fsd1',F+'fsd1L']),('now1',[F+'now1'])):
    B=R(d)
    for k,n in((3,'L_mid'),(5,'L_top')): y=A[-1,k]/np.interp(A[-1,0],B[:,0],B[:,k])-1; print(n,'t9B / %s - 1 at 300 (%%): %+.4f'%(nm,100*y))
for d in ('runs/t9B','runs/t9BL'):
    L=open(d+'/log').read(); t={int(c):float(e) for e,c in re.findall(r'^elapsed=(\S+) cycle=(\d+)',L,re.M)}; c=sorted(t); s=np.diff([t[k] for k in c])
    I={}
    for cc,x in re.findall(r'^CLEAN cycle (\d+) t2s \d it \d+ \(sum (\d+)\)',L,re.M): I[int(cc)]=I.get(int(cc),0)+int(x)
    m={}
    for l in open(d+'/smi.txt'):
        q=l.split(',')
        if len(q)==2 and q[1].strip().isdigit(): m[q[0]]=max(m.get(q[0],0),int(q[1]))
    print(d,'cycles',c[0]-32253,'-',c[-1]-32253,'median s/cycle %.3f'%np.median(s[3:]),'iterations/cycle %.1f'%np.mean(list(I.values())) if I else '','peak MiB',max(m.values()) if m else 0)
L=open('runs/t9B/log').read(); t={int(c)-32253:float(e) for e,c in re.findall(r'^elapsed=(\S+) cycle=(\d+)',L,re.M)}; print('t9B s/cycle 64-119: %.3f'%np.median([t[k]-t[k-1] for k in range(64,120)]))
