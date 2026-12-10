# the rays' intensities of the theta wall rows, from a restart file (it holds I^n of all 126 directions); no run
# python3 wallrays.py RST OUT.npz SHELL0 SHELL1 [NTHIN=24] [NOTHER=8] [NROW=8];  shells SHELL0 .. SHELL1-1 (from 0)
import sys,struct,numpy as np
p,out,s0,s1=sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4]); nth,not_,nr=[int(a) for a in (sys.argv[5:]+['24','8','8'][len(sys.argv)-5:])]
f=np.memmap(p,np.uint8,'r'); head=bytes(f[:4000000]); e=head.index(b'<par_end>')+9; e=head.index(b'\n',e-1)+1
nmb,lev=struct.unpack_from('2i',head,e); o=e+8+72; mi=struct.unpack_from('19i',head,o); bi=struct.unpack_from('19i',head,o+76); time,dt,cyc=struct.unpack_from('<2di',head,o+152); loc=np.frombuffer(head,np.int32,5*nmb,o+172).reshape(nmb,5)
assert mi[0]==bi[0] and nmb*bi[1]*bi[2]*bi[3]==mi[1]*mi[2]*mi[3] and bi[1]==mi[1],('header not understood',nmb,mi,bi)
ng,n1,n2,n3=bi[:4]; N1,N2,N3=n1+2*ng,n2+2*ng,n3+2*ng; nc=N1*N2*N3
t=head.index(b'M1TIME2A',o+172); nb=struct.unpack_from('<Q',head,t+8)[0]; ver,nslab=struct.unpack_from('2i',head,t+16); bx=np.frombuffer(head,np.dtype([('f','<u8'),('lo','<i4',3),('hi','<i4',3)]),(nb-32)//32,t+48); assert len(bx)>128,'no boxes'
sz=np.where(bx['hi'][:,0]<bx['lo'][:,0],0,np.prod(bx['hi']-bx['lo']+1,axis=1,dtype=np.int64)); off=np.r_[0,np.cumsum(sz)]
for h in range(t+16+nb,len(head)-8):                                                  # the size of a block's record, right before the data
    d=struct.unpack_from('<Q',head,h)[0]
    if d>0 and h+8+d*nmb==len(f): break
else: sys.exit('data start not found')
rec=lambda m:h+8+m*d; R=lambda q,n:np.frombuffer(f[q:q+8*n],'<f8')
def chan(m,c,b0):                                                                     # channel c of block m, ghosts cut
    b=bx[c]; a=np.full((N3,N2,N1),np.frombuffer(b['f'].tobytes(),'<f8')[0])
    if sz[c]: a[tuple(slice(l,u+1) for l,u in zip(b['lo'],b['hi']))]=R(rec(m)+b0+8*off[c],sz[c]).reshape(b['hi']-b['lo']+1)
    return a[ng:-ng,ng:-ng,ng:-ng]
ch=len(bx)-128; face=(N1+1)*N2*N3+N1*(N2+1)*N3+N1*N2*(N3+1); ok=[]                     # the last 128: I (126), E^n, a constant
mu,wm=np.polynomial.legendre.leggauss(7); mu,wm=mu[::-1],wm[::-1]; D=[];W=[]   # the code's order, n_z falling
for q in range(7):
    for k in range(18): a=(k+(.5 if q%2 else 0))*2*np.pi/18; s=np.sqrt(1-mu[q]**2); D.append((s*np.cos(a),s*np.sin(a),mu[q])); W.append(wm[q]/36)
D,W=np.array(D),np.array(W)
for x in range(5,30):                                                                 # cells of other fields before the record: the constant channel tells
    b0=8*(face+x*nc)
    if b0+8*off[-1]>d: break
    z=R(rec(0)+b0+8*off[ch+127],sz[ch+127]) if sz[ch+127] else np.zeros(1)
    if np.ptp(z)==0 and np.isfinite(z).all():
        En=chan(0,ch+126,b0); J=sum(W[q]*chan(0,ch+q,b0)[:,:,s0:s1] for q in range(126)); r=J/np.where(En[:,:,s0:s1]>0,En[:,:,s0:s1],np.nan)
        if np.isfinite(r).all() and r.min()>0: ok.append((np.ptp(r)/np.median(r),x,np.median(r),r.min(),r.max()))
assert ok,'record not found'; x=min(ok)[1]; b0=8*(face+x*nc); print(f'{p}: cycle {cyc} time {time:.6e}, {nmb} blocks {n1} x {n2} x {n3}; fields before the rays: {x}; J/E median, min, max in block 0: %.6f %.4f %.4f; candidates {len(ok)}'%min(ok)[2:])
al=float(chan(0,ch+127,b0)[0,0,s0]); assert al==0,('the set is turned, not handled here',al)
nb2,nb3=mi[2]//n2,mi[3]//n3; M={(l[1],l[2]):m for m,l in enumerate(loc)}; rows=np.r_[np.arange(nr),np.arange(mi[2]-nr,mi[2])]
I=np.zeros((126,mi[3],2*nr,s1-s0),np.float32); E=np.zeros(I.shape[1:]); rho=np.zeros(I.shape[1:])
for k3 in range(nb3):
    for side,j2 in((0,0),(1,nb2-1)):
        m=M[j2,k3]; js=slice(0,nr) if side==0 else slice(n2-nr,n2); to=(slice(k3*n3,(k3+1)*n3),slice(side*nr,(side+1)*nr)); E[to]=chan(m,ch+126,b0)[:,js,s0:s1]; rho[to]=R(rec(m),nc).reshape(N3,N2,N1)[ng:-ng,ng:-ng,ng:-ng][:,js,s0:s1]
        for q in range(126): I[(q,)+to]=chan(m,ch+q,b0)[:,js,s0:s1]
col=rho[:,[0,-1]].mean((1,2)); o_=np.argsort(col,kind='stable'); thin=o_[:nth]; oth=o_[nth:][np.linspace(0,len(o_)-nth-1,not_).astype(int)]; k=np.r_[thin,oth]   # thinnest columns of the two wall rows, then evenly over the rest
if I.min()<0: print('WARNING: shells without stored rays in the range (I = -1):',np.unique(np.where(I<0)[3])+s0)
np.savez_compressed(out,I=I[:,k],E=E[k],rho=rho[k],phi=k,rows=rows,shells=np.arange(s0,s1),D=D,W=W,nthin=nth,time=time,cycle=cyc,n=mi[1:4]); import os; print('columns',k.tolist()); print('%s: %.1f MB'%(out,os.path.getsize(out)/1e6))
