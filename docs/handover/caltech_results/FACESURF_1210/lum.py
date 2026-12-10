import re,numpy as np,os
X='/resnick/scratch/jingze/sweeps_1210/runs/'; rd=lambda p:np.array([[float(v) for v in l.split()] for l in open(p) if l[0]!='#']); A={'sw2':[X+'sw2',X+'sw2c'],'bud1':[X+'bud1']}
for a in('rfsd2','fsd2'):
    if os.path.exists(f'runs/{a}/t9l62.user.hst') and f' {a} done rc=0' in open('status').read(): A[a]=['runs/'+a]
H={}
for a,d in A.items():
    h={}
    for p in d:
        for r in rd(p+'/t9l62.user.hst'): h[round((r[0]-2.970084e6)/95.146)]=r
    H[a]=h
print('cycles',sorted(H['sw2'])[0],sorted(H['sw2'])[-1])
for k,n in((3,'L_mid'),(4,'L_int'),(5,'L_top')):
    for a in A:
        if a!='sw2': print(n,a,'/ sw2 - 1 (%) at cycle 1 5 10 20 30 40:',' '.join('%+.3f'%(100*(H[a][c][k]/H['sw2'][c][k]-1)) if c in H[a] and c in H['sw2'] else '-' for c in(1,5,10,20,30,40)))
for a in A:
    L=open(A[a][0]+'/log').read(); t={int(c)-32253:float(e) for e,c in re.findall(r'^elapsed=(\S+) cycle=(\d+)',L,re.M)}; I=[(int(x),int(n)) for c,x,n in re.findall(r'^CLEAN cycle (\d+) t2s \d it \d+ \(sum (\d+)\).*solves (\d+)',L,re.M) if 4<=int(c)-32253<23]; print(a,'s/cycle 5-23: %.3f'%((t[23]-t[4])/19),'iterations, solves per stage %.1f %.2f'%tuple(np.mean(I,0)),'CW',L.count('CLEAN WARNING'),'RETRY',len(re.findall('^DT_RETRY',L,re.M)))
