import re,glob,sys,numpy as np; sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
R=lambda n:np.array([[float(v) for v in l.split()] for l in open('runs/%s/t9l62.user.hst'%n) if l[0]!='#'])
T,F=R('t9T'),R('t9F'); m=min(len(T),len(F),201)
for k,n in((3,'L_mid'),(5,'L_top')): y=F[:m,k]/T[:m,k]-1; print(n,'t9F/t9T - 1 (%%): at 100 %+.3f, at 200 %+.3f, mean 100-200 %+.3f | drift 1->200 t9T %+.3f %%, t9F %+.3f %%'%(100*y[100],100*y[m-1],100*(F[100:m,k].mean()/T[100:m,k].mean()-1),100*(T[m-1,k]/T[1,k]-1),100*(F[m-1,k]/F[1,k]-1)))
for n in ('t9T','t9F'):
    L=open('runs/%s/log'%n).read(); t={int(c):float(e) for e,c in re.findall(r'^elapsed=(\S+) cycle=(\d+)',L,re.M)}; I={}
    for cc,x in re.findall(r'^CLEAN cycle (\d+) t2s \d it \d+ \(sum (\d+)\)',L,re.M): I[int(cc)]=I.get(int(cc),0)+int(x)
    mm={}
    for l in open('runs/%s/smi.txt'%n):
        q=l.split(',')
        if len(q)==2 and q[1].strip().isdigit(): mm[q[0]]=max(mm.get(q[0],0),int(q[1]))
    dt=[float(d) for d in re.findall(r'^elapsed=\S+ cycle=\d+ time=\S+ dt=(\S+)',L,re.M)]
    print(n,'s/cycle 64-119 median %.3f'%np.median([t[k]-t[k-1] for k in range(64,120)]),'| setup to cycle 0 %.0f s'%t[0],'| iterations/cycle %.1f'%np.mean([v for c,v in I.items() if c<=200]),'| peak MiB',max(mm.values()),'| CW',L.count('CLEAN WARNING'),'RETRY',len(re.findall('^DT_RETRY',L,re.M)),'| median dt %.3f'%np.median(dt[:200]))
cy=lambda p:int(re.search(rb'cycle=\s*(\d+)',open(p,'rb').read(4096))[1])
g=lambda n,c:[p for p in glob.glob('runs/%s/bin/*.vet_e.*.bin'%n) if cy(p)==c][0]
for c in (0,100,200):
    a=vett.read_bin(g('t9F',c))['vet_e'].astype(float).mean((0,1)); b=vett.read_bin(g('t9T',c))['vet_e'].astype(float).mean((0,1)); r=a/b-1; i=np.abs(r).argmax(); print('cycle %d: shell mean E t9F/t9T - 1: largest %+.3f %% at shell %d, median |.| %.4f %%, shells > .1 %%: %d'%(c,100*r[i],i,100*np.median(np.abs(r)),(np.abs(r)>1e-3).sum()))
