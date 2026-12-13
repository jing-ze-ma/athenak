# 09i124/125 B2 summary from flip0b_B3.txt (FLIP0B lines), box_s_B3.txt (rule (b) s per box cell per window), box_vv_B3.npz (vet_vet box)
import collections,numpy as np
c_light=2.99792458e10
flipw=collections.defaultdict(set)  # window start -> set of (k,j,i) with |s|>.05
for l in open('box_s_B3.txt'):
    if l[0]=='#': continue
    w,k,j,i,s=l.split(); w0=int(w.split('-')[0])
    if abs(float(s))>.05: flipw[w0].add((int(k),int(j),int(i)))
def flipping(c):
    for w0,S in flipw.items():
        if w0<=c<=w0+7: return S
    return set()
nb={0:(0,0,-1),1:(0,-1,0),2:(-1,0,0)}   # face of upper cell (k,j,i) in dir d borders (k,j,i)+off
W=collections.defaultdict(dict); per=collections.defaultdict(lambda:[0,0,0,0,0]); A=[]; B=[]
for l in open('flip0b_B3.txt'):
    p=l.split(); c=int(p[2]); st=int(p[4]); d=int(p[6]); k,j,i=map(int,p[8:11]); w=float(p[12]); kin=float(p[24]); tel=float(p[26]); F=float(p[28]); EL=float(p[30]); ER=float(p[32])
    if st==1: W[(d,k,j,i)][c]=w
    dk,dj,di=nb[d]; cells={(k,j,i),(k+dk,j+dj,i+di)}; S=flipping(c); onf=bool(cells&S)
    neg=tel<0; opp=tel*kin<0; q=per[(c,st)]; q[0]+=1; q[1]+=neg; q[2]+=opp; q[3]+=neg and onf; q[4]+=onf
    if onf:
        Eu=EL if F>0 else ER; A.append(abs(tel)/(c_light*Eu)); B.append((1-w)*abs(tel)/abs(F) if F!=0 else np.nan)
alt=sum(1 for f,cw in W.items() if len(cw)>=4 and sum(1 for a,b in zip(*[[cw[x+1]-cw[x] for x in sorted(cw)[:-1] if x+1 in cw]]*2) if 0) >=0) # placeholder
def nalt(cw):
    cs=sorted(cw); dw=[cw[b]-cw[a] for a,b in zip(cs,cs[1:]) if b==a+1]
    return sum(1 for a,b in zip(dw,dw[1:]) if a*b<0 and abs(a)>.02 and abs(b)>.02)
faces=[f for f,cw in W.items() if len(cw)>=4]; altf=[f for f in faces if nalt(W[f])>=3]
print('(1) stage-1 faces printed in >= 4 consecutive cycles: %d; w alternating (>= 3 sign changes of dw, |dw| > .02): %d (upper cell shell < 160: %d)'%(len(faces),len(altf),sum(f[3]<160 for f in altf)))
print('(2)/(c) per cycle (stage 1 and 2 summed): faces printed / tel<0 / tel*kin<0 / tel<0 bordering a flipping cell / faces bordering a flipping cell')
for c in sorted({c for c,_ in per}):
    t=[sum(per[(c,s)][x] for s in (1,2,3) if (c,s) in per) for x in range(5)]
    print('  cycle %d: %d / %d / %d / %d / %d   (frac of tel<0 faces at flipping cells: %s)'%(c,*t,'%.2f'%(t[3]/t[1]) if t[1] else '-'))
A=np.array(A); B=np.array(B); B=B[np.isfinite(B)]
if len(A): print('(a) faces of flipping cells (all printed stages, %d face-stages): |tel|/(c E_upwind) median %.3g p90 %.3g max %.3g; (1-w)|tel|/|F| median %.3g p90 %.3g max %.3g'%(len(A),np.median(A),np.percentile(A,90),A.max(),np.median(B),np.percentile(B,90),B.max()))
z=np.load('box_vv_B3.npz'); cy=z['cycles']; D11=z['vet_d11']
allS=set().union(*flipw.values()); nal=[]
for (k,j,i) in sorted(allS):
    x=D11[:,k-176,j-136,i-150]; dx=np.diff(x); n=sum(1 for a,b in zip(dx,dx[1:]) if a*b<0 and abs(a)>1e-3*abs(x).mean() and abs(b)>1e-3*abs(x).mean())
    sa=sum(1 for a,b in zip(dx,dx[1:]) if a*b<0); nal.append((n,sa,len(dx)-1,np.ptp(x)/abs(x).mean()))
if nal: n=np.array(nal); print('(b) D11 of the %d box cells that flip in some window, cycles %d-%d: sign changes of dD11 (|dD11| > 1e-3 D11) median %d of %d possible (max %d); any sign change median %d; D11 range/mean median %.3g'%(len(nal),cy[0],cy[-1],np.median(n[:,0]),int(n[0,2]),n[:,0].max(),np.median(n[:,1]),np.median(n[:,3])))
# J/E proxy: the isotropic fallback (J < closure_ray_min E) gives D = 1/3 diag, 0 off-diag
iso=(np.abs(z['vet_d11']-1/3)<1e-9)&(np.abs(z['vet_d22']-1/3)<1e-9)&(np.abs(z['vet_d33']-1/3)<1e-9)&(np.abs(z['vet_d12'])<1e-12)&(np.abs(z['vet_d13'])<1e-12)&(np.abs(z['vet_d23'])<1e-12)
print('isotropic-fallback D (=1/3 I) in the box, per cycle: %s'%(' '.join(str(int(x)) for x in iso.reshape(len(cy),-1).sum(1))))
sw=[]
for (k,j,i) in sorted(allS):
    s=iso[:,k-176,j-136,i-150]; sw.append((int(s.sum()),int(np.sum(s[1:]!=s[:-1]))))
if sw: a=np.array(sw); print('flipping box cells: %d; cycles in isotropic fallback median %d (max %d) of %d; switches rays<->isotropic median %d (max %d); cells that switch at least once: %d'%(len(sw),np.median(a[:,0]),a[:,0].max(),len(cy),np.median(a[:,1]),a[:,1].max(),int((a[:,1]>0).sum())))
