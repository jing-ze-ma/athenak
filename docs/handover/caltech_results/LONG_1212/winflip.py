# 09i92 window count: rule (b) as flip72/flipbis (8-cycle windows, s = mean (-1)^n ln(E_n/E_(n-1)) less shell median, |s|>.05), within one 64-cycle window [C, C+64];
# + edge census at C: cells at shells < 160 whose E differs by > 9x from a face neighbour
import sys,glob,re,numpy as np; sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
run,C=sys.argv[1],int(sys.argv[2]); cut=160; TH=(.05,.1,.2,.5,1.)
cy=lambda p:int(re.search(rb'cycle=\s*(\d+)',open(p,'rb').read(4096))[1])
f={}
for p in glob.glob('runs/%s/bin/*.vet_e.*.bin'%run):
    c=cy(p)
    if C<=c<=C+64: f[c]=p
E=lambda n:vett.read_bin(f[n])['vet_e'].astype(float)
miss=[n for n in range(C,C+65) if n not in f]
print('%s window %d-%d: vet_e files %d, missing %s'%(run,C,C+64,len(f),miss[:8]))
C=min(f)
while 'vet_e' not in vett.read_bin(f[C]): print('  cycle %d file has no vet_e field (%s): skipped'%(C,f[C].split('/')[-1])); del f[C]; C=min(f)
e=E(C); lr=np.log(np.abs(e)+1e-300); edge=np.zeros(e.shape,bool)
for ax in range(e.ndim):
    d=np.abs(np.diff(lr,axis=ax))>np.log(9.); sl1=[slice(None)]*e.ndim; sl2=[slice(None)]*e.ndim; sl1[ax]=slice(0,-1); sl2[ax]=slice(1,None)
    edge[tuple(sl1)]|=d; edge[tuple(sl2)]|=d
print('edge census at cycle %d: cells (shells < %d) with E > 9x off a face neighbour: %d (>= %d: %d); E<=0 cells: %d'%(C,cut,int(edge[...,:cut].sum()),cut,int(edge[...,cut:].sum()),int((e<=0).sum())))
if edge[...,:cut].any(): ix=np.argwhere(edge[...,:cut]); print('  first edge cells (k,j,shell):',' '.join(str(tuple(int(v) for v in c)) for c in ix[:12]))
tot=[0,0]; h=np.zeros((2,len(TH)),int); smax=[0.,0.]; u=None; rows=[]
for w in range(C+1,C+57,8):
    if any(n not in f for n in range(w-1,w+8)): continue
    s=0.; e0=E(w-1)
    for n in range(w,w+8): e=E(n); s=s+(-1)**n*np.log(e/e0)/8; e0=e
    s=np.abs(s-np.median(s.reshape(-1,s.shape[-1]),0)); b=s>.05; u=b if u is None else (u|b)
    for i,q in enumerate((s[...,:cut],s[...,cut:])): h[i]+=[int((q>t).sum()) for t in TH]; smax[i]=max(smax[i],float(q.max()))
    rows.append((w,int(b[...,:cut].sum()),int(b[...,cut:].sum())))
print('rule (b): %d windows, flips < %d: %d, >= %d: %d; distinct cells %d (< %d: %d)'%(len(rows),cut,sum(r[1] for r in rows),cut,sum(r[2] for r in rows),int(u.sum()) if u is not None else 0,cut,int(u[...,:cut].sum()) if u is not None else 0))
print('|s| bins %s: < %d %s max %.3f | >= %d %s max %.3f'%(TH,cut,list(h[0]),smax[0],cut,list(h[1]),smax[1]))
print('per window:',' '.join('%d-%d:%d/%d'%(w,w+7,a,b) for w,a,b in rows))
if u is not None and u[...,:cut].any(): ix=np.argwhere(u[...,:cut]); print('  flip cells < %d (k,j,shell):'%cut,' '.join(str(tuple(int(v) for v in c)) for c in ix[:20]))
