# rule (b) per 8-step window (as winflip2) restricted to the box k 93-99, j 195-203, shells 150-162 of run dir D; writes box E per cycle (npz) + s per box cell per window (txt)
import sys,glob,re,numpy as np; sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
D,C=sys.argv[1],int(sys.argv[2]); K,J,I=slice(176,183),slice(136,145),slice(150,163)
cy=lambda p:int(re.search(rb'cycle=\s*(\d+)',open(p,'rb').read(4096))[1])
f={cy(p):p for p in glob.glob(D+'/bin/*.vet_e.*.bin')}; f={c:p for c,p in f.items() if c>C}
full={c:vett.read_bin(p)['vet_e'].astype(float) for c,p in sorted(f.items())}
cs=sorted(full); box=np.array([full[c][K,J,I] for c in cs]); np.savez_compressed('box_E_B3.npz',cycles=np.array(cs),E=box,k0=176,j0=136,i0=150)
out=open('box_s_B3.txt','w'); out.write('# window k j shell s   (rule (b): s = mean (-1)^n dlnE over 8 steps less the full-shell median, |s|>.05 flips)\n')
for w in range(cs[0]+1,cs[-1]-6,8):
    if any(n not in full for n in range(w-1,w+8)): continue
    s=0.; e0=full[w-1]
    for n in range(w,w+8): e=full[n]; s=s+(-1)**n*np.log(e/e0)/8; e0=e
    s=s-np.median(s.reshape(-1,s.shape[-1]),0); b=s[K,J,I]
    for (k,j,i),v in np.ndenumerate(b): out.write('%d-%d %d %d %d %.4f\n'%(w,w+7,k+176,j+136,i+150,v))
    print('window %d-%d: box cells |s|>.05: %d (max %.3f); whole domain < 160: %d'%(w,w+7,int((np.abs(b)>.05).sum()),float(np.abs(b).max()),int((np.abs(s[...,:160])>.05).sum())))
