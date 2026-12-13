# cut vet_vet (all components) of the box k 93-99, j 195-203, shells 150-162 for every cycle of run dir D -> box_vv_B2.npz
import sys,glob,re,numpy as np; sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
D=sys.argv[1]; K,J,I=slice(93,100),slice(195,204),slice(150,163)
cy=lambda p:int(re.search(rb'cycle=\s*(\d+)',open(p,'rb').read(4096))[1])
f={cy(p):p for p in glob.glob(D+'/bin/*.vet_vet.*.bin')}; o={}; cs=sorted(c for c in f if c>30000)
keys=None
for c in cs:
    d=vett.read_bin(f[c]); keys=keys or sorted(k for k in d if hasattr(d[k],'shape') and d[k].ndim==3)
    for k in keys: o.setdefault(k,[]).append(d[k][K,J,I].astype(np.float64))
np.savez_compressed('box_vv_B2.npz',cycles=np.array(cs),**{k:np.array(v) for k,v in o.items()},k0=93,j0=195,i0=150)
print('vet_vet cycles',len(cs),'components',keys)
