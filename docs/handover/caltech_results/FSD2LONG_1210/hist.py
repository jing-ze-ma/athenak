import sys,re,numpy as np,os
t9=sys.argv[1]=='t9'; S='/resnick/scratch/jingze/'; rd=lambda p:np.array([[float(v) for v in l.split()] for l in open(p) if l[0]!='#']); R={'sw2':['runs/sw2L'],'fsd2':['runs/fsd2L']} if t9 else {a:[f'runs/m_{a}_1',f'runs/m_{a}_2'] for a in('sw2','fsd2')}; H={}
for a,D in R.items():
    b='t9l62' if t9 else 'm35mms'; h={}; dt=[]; s=[]; I=[]; w=r=0
    for d in D:
        for q in rd(f'{d}/{b}.user.hst'): h[round(q[0],3)]=q
        L=open(d+'/log').read(); T=[(int(c),float(e),float(x)) for e,c,x in re.findall(r'^elapsed=(\S+) cycle=(\d+) time=\S+ dt=(\S+)',L,re.M)]; dt+=[x[2] for x in T]; s+=list(np.diff([x[1] for x in T])[3:-1]); w+=L.count('CLEAN WARNING'); r+=len(re.findall('^DT_RETRY',L,re.M)); I+=[int(x) for x in re.findall(r'^CLEAN cycle \d+ t2s \d it \d+ \(sum (\d+)\)',L,re.M)]
    H[a]=h; print(a,'CW',w,'RETRY',r,'median dt %.4f'%np.median(dt),'median s/cycle %.3f'%np.median(s),'iterations per stage %.1f'%np.mean(I))
a,b=H['sw2'],H['fsd2']; k=sorted(a); k2=np.array(sorted(b)); o=[]
for c,n in((3,'L_mid'),(5,'L_top')):
    y=np.array([np.interp(t,k2,[b[q][c] for q in k2])/a[t][c]-1 for t in k if k2[0]<=t<=k2[-1]]); print(n,'fsd2/sw2 - 1 (%%): end %+.4f, largest %+.4f, at quarters'%(100*y[-1],100*y[np.abs(y).argmax()]),' '.join('%+.4f'%(100*y[int(f*(len(y)-1))]) for f in(.25,.5,.75)))
