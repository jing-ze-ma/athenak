# rule (b) as winflip.py (8-step windows, s = mean (-1)^n dlnE less shell median, |s| > .05; < 160 / >= 160) on the vet_e files of any folder, every step from cycle C+1
import sys,glob,re,numpy as np; sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
d,C=sys.argv[1],int(sys.argv[2]); cut=160
cy=lambda p:int(re.search(rb'cycle=\s*(\d+)',open(p,'rb').read(4096))[1])
f={}
for p in glob.glob(d+'/bin/*.vet_e.*.bin'):
    c=cy(p)
    if c>C: f[c]=p
f={c:p for c,p in f.items() if 'vet_e' in vett.read_bin(p)} if len(f)<200 else f
E=lambda n:vett.read_bin(f[n])['vet_e'].astype(float); cs=sorted(f); print('%s: vet_e cycles %d..%d (%d)'%(d,cs[0],cs[-1],len(cs)))
rows=[]
for w in range(cs[0]+1,cs[-1]-6,8):
    if any(n not in f for n in range(w-1,w+8)): continue
    s=0.; e0=E(w-1)
    for n in range(w,w+8): e=E(n); s=s+(-1)**n*np.log(e/e0)/8; e0=e
    s=np.abs(s-np.median(s.reshape(-1,s.shape[-1]),0)); b=s>.05; rows.append((w,int(b[...,:cut].sum()),int(b[...,cut:].sum()),float(s[...,cut:].max())))
print('windows:',' '.join('%d-%d:%d/%d(max %.3f)'%(w,w+7,a,b,m) for w,a,b,m in rows)); print('total < 160: %d, >= 160: %d'%(sum(r[1] for r in rows),sum(r[2] for r in rows)))
