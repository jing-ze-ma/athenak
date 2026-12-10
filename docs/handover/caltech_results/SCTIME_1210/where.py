import glob,sys,numpy as np; sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
W='/resnick/scratch/jingze/scf_1209/runs/'; g=lambda a,k:vett.read_bin(sorted(glob.glob(W+a+'/bin/*.%s.*.bin'%k))[-1]); E={a:g(a,'vet') for a in('c_trunk','c_t1','c_t2')}; x=E['c_trunk']; rf=np.asarray(x['_x1f'],float); dr=np.diff(rf); E={a:v['vet_e'].astype(float) for a,v in E.items()}
p=sorted(glob.glob('/resnick/scratch/jingze/cand4_1209/runs/t9p/bin/*.vet.*.bin'))[-1]; chi=vett.read_bin(p)['vet_chi'].astype(float).mean((0,1)); tau=np.cumsum((chi*dr)[::-1])[::-1]
for a,b in(('c_t1','c_trunk'),('c_t2','c_trunk'),('c_t1','c_t2')):
    q=E[a]/E[b]-1; d=np.abs(q); i=np.unravel_index(d.argmax(),d.shape); print(f'{a} / {b}: largest {q[i]:+.2e} at k,j,i {i} tau {tau[i[2]]:.1e}; cells > 10 %: {(d>.1).sum()}, > 100 %: {(d>1).sum()} of {d.size}; min E {E[a].min():.2e}')
    for lo,hi in((10,1e99),(1,10),(.1,1),(.01,.1),(1e-4,.01),(0,1e-4)):
        s=(tau>lo)&(tau<=hi); z=d[...,s]; print(f'    tau {lo:g}-{hi:g}: shells {s.sum()} rms {np.sqrt((z**2).mean()):.2e} median {np.median(z):.2e} largest {z.max():.2e} cells > 10 % {(z>.1).sum()} | shell mean E ratio - 1: {(E[a][...,s].mean((0,1))/E[b][...,s].mean((0,1))-1).mean():+.2e}')
