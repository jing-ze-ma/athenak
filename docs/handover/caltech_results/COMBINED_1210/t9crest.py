import re,numpy as np
N='/resnick/scratch/jingze/nf_1210/runs/'; X='/resnick/scratch/jingze/nf2_1210/runs/'
R=lambda d:np.vstack([[[float(v) for v in l.split()] for l in open(p+'/t9l62.user.hst') if l[0]!='#'] for p in d])
A=R([X+'t9C',X+'t9CL']); B=R([N+'t9B',N+'t9BL'])
for k,n in((3,'L_mid'),(5,'L_top')): print(n,'t9C/t9B - 1 at 300 (%%): %+.4f, mean 200-300 %+.4f, largest %+.4f | drift 0->300 t9C %+.3f %% t9B %+.3f %%'%(100*(A[-1,k]/B[-1,k]-1),100*(A[-101:,k].mean()/B[-101:,k].mean()-1),100*np.abs(A[:,k]/B[:len(A),k]-1).max(),100*(A[-1,k]/A[0,k]-1),100*(B[-1,k]/B[0,k]-1)))
for d in (X+'t9C',X+'t9CL'):
    L=open(d+'/log').read(); t={int(c):float(e) for e,c in re.findall(r'^elapsed=(\S+) cycle=(\d+)',L,re.M)}; I={}
    for cc,x in re.findall(r'^CLEAN cycle (\d+) t2s \d it \d+ \(sum (\d+)\)',L,re.M): I[int(cc)]=I.get(int(cc),0)+int(x)
    m={}
    for l in open(d+'/smi.txt'):
        q=l.split(',')
        if len(q)==2 and q[1].strip().isdigit(): m[q[0]]=max(m.get(q[0],0),int(q[1]))
    c=sorted(t); print(d.split('/')[-1],'median s/cycle %.3f'%np.median(np.diff([t[k] for k in c])[3:]),'iterations/cycle %.1f'%np.mean(list(I.values())),'peak MiB',max(m.values()),'CW',L.count('CLEAN WARNING'),'RETRY',len(re.findall('^DT_RETRY',L,re.M)))
L=open(X+'t9C/log').read(); t={int(c)-32253:float(e) for e,c in re.findall(r'^elapsed=(\S+) cycle=(\d+)',L,re.M)}; print('t9C s/cycle 64-119: %.3f'%np.median([t[k]-t[k-1] for k in range(64,120)]))
L=open(X+'t9v/log').read(); print('t9v light/I lines:'); [print('  ',l[:220]) for l in L.splitlines() if re.search(r'light|lowest I|I_min|min I',l)][:12]
