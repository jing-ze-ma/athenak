import re,sys,glob,numpy as np; sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
W='/resnick/scratch/jingze/cand4_1209/runs/'; c0=157890
for a in sys.argv[1:]:
    t=open(f'{W}{a}/log',errors='replace').read(); X={}
    for c,s,v in re.findall(r'^CLEAN XT cycle (\d+) t2s (\d) write-back closure (\S+)',t,re.M): X.setdefault(int(c)-c0+1,{})[s]=float(v)
    E={int((x:=vett.read_bin(f))['cycle'])-c0:x['vet_e'] for f in sorted(glob.glob(f'{W}{a}/bin/*.vet.*.bin'))}; print('##',a)
    for n in range(3,12):   # one-cycle outlier of state n: E(n) against the mean of n-1, n+1
        o=E[n]/(.5*(E[n-1]+E[n+1]))-1; o-=np.median(o.reshape(-1,o.shape[-1]),0); k=np.unravel_index(np.abs(o).argmax(),o.shape); print(f'  state after cycle {n}: XT stage1 {X[n].get("2",0):.2e} stage2 {X[n].get("3",0):.2e} | largest one-cycle outlier {o[k]:+.3e} at (k,j,i) {tuple(int(q) for q in k)} | cells > 1e-2: {(np.abs(o)>1e-2).sum()}')
