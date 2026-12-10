import sys,glob,numpy as np; sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
A='/resnick/scratch/jingze/cand4_1209/runs/t9p/bin/t9l62.vet.*.bin'
for p in sorted(glob.glob(A)):
    with open(p,'rb') as f: cy=int(f.read(400).split(b'cycle=')[1].split()[0])
    if cy not in(32054,32059): continue
    x=vett.read_bin(p); rf=np.asarray(x['_x1f'],float); dr=np.diff(rf); r=.5*(rf[1:]+rf[:-1]); chi=x['vet_chi'].astype(float); t=chi*dr; w=np.max([x['vet_'+k] for k in('w1m','w1p','w2m','w2p','w3m','w3p')],0); tau=np.cumsum((chi.mean((0,1))*dr)[::-1])[::-1]; s=np.where((tau<=10)&(tau>1))[0]; print(p.split('/')[-1],'cycle',cy,'largest chi dr %.3e; tau 10 at shell %d, tau 1 at %d'%(t.max(),s[0],s[-1]))
    for a in(10,1e2,1e3,1e4,1e5): m=t>a; v=w[m]; print('  chi dr > %g: cells %d, with w > 0: %d, w > 1e-10: %d, w > 1e-3: %d, largest w %.3e'%(a,m.sum(),(v>0).sum(),(v>1e-10).sum(),(v>1e-3).sum(),v.max() if v.size else 0)+('; shells with w > 0: %d-%d'%tuple(np.where((m&(w>0)).any((0,1)))[0][[0,-1]]) if (v>0).any() else ''))
    for nm in('w1m','w1p','w2m','w2p','w3m','w3p'): q=x['vet_'+nm]; print('   ',nm,' '.join('>%g: %d, %.2e'%(a,(q[t>a]>0).sum(),q[t>a].max() if (t>a).any() else 0) for a in(1e2,1e3,1e4)))
