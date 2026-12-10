import sys,glob,re,numpy as np; sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
f={}
for d in('sw2','sw2c'):
    for p in glob.glob(f'runs/{d}/bin/*.vet_e.*.bin'): f[int(re.search(rb'cycle=\s*(\d+)',open(p,'rb').read(4096))[1])-32253]=p
g=lambda n:{tuple(int(q) for q in s.split()[:3]) for s in open(n) if s[0]!='#'}; s1,s2=g('flipcells_sw1.txt'),g('flipcells_sw2.txt')
for a in(17,25,33):
    s=0.; e0=vett.read_bin(f[a-1])['vet_e'].astype(float)
    for n in range(a,a+8): e=vett.read_bin(f[n])['vet_e'].astype(float); s=s+(-1)**n*np.log(e/e0)/8; e0=e
    s=np.abs(s-np.median(s.reshape(-1,s.shape[-1]),0)); c=[tuple(int(v) for v in q) for q in np.argwhere(s>.05)]; print(f'sw2 cycles {a}-{a+7}: flipping {len(c)} (shell < 160: {sum(q[2]<160 for q in c)}), largest {s.max():.3f}, deepest shell {min(q[2] for q in c)}; in sw1 list {len(set(c)&s1)}, in sw2 17-24 list {len(set(c)&s2)}, in neither {len(set(c)-s1-s2)}'); print('    ',' '.join(f'{q}:{s[q]:.3f}' for q in sorted(c,key=lambda q:-s[q])[:20]))
