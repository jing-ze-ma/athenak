# B3h: cut hydro_w (dens, eint) + vet_e of the B3 box every cycle -> box_h_B3h.npz
import sys,glob,re,numpy as np; sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
D=sys.argv[1]; K,J,I=slice(176,183),slice(136,145),slice(150,163)
cy=lambda p:int(re.search(rb'cycle=\s*(\d+)',open(p,'rb').read(4096))[1])
h={cy(p):p for p in glob.glob(D+'/bin/*.hydro_w.*.bin')}; e={cy(p):p for p in glob.glob(D+'/bin/*.vet_e.*.bin')}
cs=sorted(c for c in set(h)&set(e) if c>30000); o={'cycles':np.array(cs)}
for nm,src,keys in (('h',h,('dens','eint')),('e',e,('vet_e',))):
    for k in keys: o[k]=np.array([vett.read_bin(src[c])[k][K,J,I].astype(np.float64) for c in cs])
np.savez_compressed('box_h_B3h.npz',**o,k0=176,j0=136,i0=150); print('cycles',len(cs))
