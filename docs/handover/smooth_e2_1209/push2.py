# push.py LABEL DIR_A DIR_B: false lateral force and velocity of run A against run B (same flux), per decade of tau; rule in XTALK 12-09 23:07
import sys,glob,re,numpy as np
from concurrent.futures import ThreadPoolExecutor as TP
def rd(f):
    b=open(f,'rb'); b.readline(); n=int(b.readline().split(b'=')[-1]); p={}
    for _ in range(n-1): k,v=[x.strip() for x in b.readline().decode().split('=')]; p[k]=v
    nv=int(b.readline().split(b'=')[-1]); names=b.readline().decode().split(':')[1].split(); h=b.read(int(b.readline().split(b'=')[-1])).decode(); ls,vs=int(p['size of location']),int(p['size of variable']); ca=int(p.get('coordinate arrays','0'))
    g=lambda s,q:int(re.search(r'<%s>(?:(?!\n<).)*?\n\s*%s\s*=\s*(\d+)'%(s,q),h,re.S)[1])
    N=[g('mesh','nx%d'%d) for d in (1,2,3)]; o=np.zeros((nv,N[2],N[1],N[0])); X=[np.zeros(m) for m in N]
    while True:
        q=b.read(24)
        if len(q)<24: break
        I=np.frombuffer(q,np.int32); L=np.frombuffer(b.read(16),np.int32); lim=np.frombuffer(b.read(6*ls),'f%d'%ls); m=[int(I[2*d+1]-I[2*d]+1) for d in range(3)]
        if ca:
            c=np.frombuffer(b.read((2*sum(m)+3)*ls),'f%d'%ls)
            for d in range(3):
                # length-m monotone run inside the block limits = centres
                for s in range(len(c)-m[d]+1):
                    w=c[s:s+m[d]]
                    if w[0]>lim[2*d] and w[-1]<lim[2*d+1] and (np.diff(w)>0).all(): X[d][L[d]*m[d]:(L[d]+1)*m[d]]=w; break
                else: raise SystemExit('no centres')
        z=np.frombuffer(b.read(nv*m[0]*m[1]*m[2]*vs),'f%d'%vs).reshape(nv,m[2],m[1],m[0]); o[:,L[2]*m[2]:(L[2]+1)*m[2],L[1]*m[1]:(L[1]+1)*m[1],L[0]*m[0]:(L[0]+1)*m[0]]=z
    return dict(zip(names,o)),X,float(p['time'])
lab,A,B=sys.argv[1:4]; G=lambda d,v:sorted(glob.glob(d+'/bin/*.%s.*.bin'%v))
w0,X,_=rd(G(B,'hydro_w')[0]); wB,_,tB=rd(G(B,'hydro_w')[-1]); wA,_,tA=rd(G(A,'hydro_w')[-1]); wA0=rd(G(A,'hydro_w')[0])[0]
r,th,ph=X; rho=w0['dens']; rf=np.r_[r[0]-(r[1]-r[0])/2,(r[1:]+r[:-1])/2,r[-1]+(r[-1]-r[-2])/2]; tau=np.cumsum((.34*rho.mean((0,1))*np.diff(rf))[::-1])[::-1]; g=4.64494e27/r**2
print('==',lab,'times',tA,tB,'start dumps equal',all((w0[k]==wA0[k]).all() for k in w0),'r %.4e..%.4e dth %.3e dph %.3e'%(r[0],r[-1],th[1]-th[0],ph[1]-ph[0]))
Bn=[(a,b,np.where((tau>=a)&(tau<b))[0]) for a,b in ((.01,.1),(.1,1),(1,10),(10,30))]
def force(E): # periodic in phi assumed; theta edges dropped
    fp=-(np.roll(E,-1,0)-np.roll(E,1,0))/(2*(ph[1]-ph[0])*r*np.sin(th)[:,None])/3/rho
    ft=np.zeros_like(E); ft[:,1:-1]=-(E[:,2:]-E[:,:-2])/(2*(th[1]-th[0])*r)/3/rho[:,1:-1]
    return np.array([ft,fp])[:,1:-1,2:-2]/g
def side(E): # one-sided differences (sees noise that alternates from cell to cell): the larger of a cell's two faces, theta and phi
    p=np.diff(E,axis=0)/((ph[1]-ph[0])*r*np.sin(th)[:,None]); t=np.diff(E,axis=1)/((th[1]-th[0])*r); R=3*rho[1:-1,2:-2]*g
    return np.array([np.maximum(abs(t[1:-1,2:-1]),abs(t[1:-1,1:-2])),np.maximum(abs(p[1:]),abs(p[:-1]))[:,2:-2]])/R
FA,FB=G(A,'vet_e'),G(B,'vet_e'); n=min(len(FA),len(FB)); V=0.; SD={}; LQ=[]; LC=[]; T0=None; S=[]; rms=lambda x:np.sqrt((x**2).mean())
def one(i):
    a,_,ta=rd(FA[i]); b,_,tb=rd(FB[i]); a=list(a.values())[0]; b=list(b.values())[0]; assert abs(ta-tb)<1e-4*max(tb,1)
    o=side(a-b); SD[i]=[(rms(o[...,z]),o[...,z].max()) for *_,z in Bn]; return force(a-b),(a/b-1)[1:-1,2:-2],force(b),tb
with TP(6) as ex:
    for q,(f,de,fr,t) in enumerate(ex.map(one,range(n))):
        dt=0 if T0 is None else t-T0; T0=t; V=V+f*g*dt; FR=fr; Q=q and np.array([((f*g*dt)[...,i]**2).mean() for *_,i in Bn]); C1=[float((f[...,i]*P[...,i]).mean()/max(1e-99,np.sqrt((f[...,i]**2).mean()*(P[...,i]**2).mean()))) for *_,i in Bn] if q else None; P=f; LQ.append(Q); LC.append(C1)
        S.append([t]+[[rms(f[...,i]),abs(f[...,i]).max(),rms(V[...,i]),abs(V[...,i]).max(),rms(de[...,i]),abs(f[...,i].mean((1,2))).max()] for _,_,i in Bn])

for m,(lo,hi,i) in enumerate(Bn):
    s=np.array([x[m+1] for x in S]); q=np.array([0*LQ[1][m]]+[z[m] for z in LQ[1:]]); cq=np.sqrt(np.cumsum(q)); v=np.sort((V[...,i]**2).ravel())[::-1]; h=n//2
    print('tau %g-%g: largest a/g ALL cycles %.2e at cycle %d; cycles > 1e-3: %s | rms v over a random walk of the same kicks at cycle 10 20 30 40 50 last: %s | kick correlation with the cycle before, median (>=12) %.2f | share of v^2 in the top 10 | 100 of %d values %.2f %.2f'%(lo,hi,s[:,1].max(),s[:,1].argmax(),np.where(s[:,1]>1e-3)[0].tolist(),' '.join('%.2f'%(s[k,2]/max(cq[k],1e-99)) for k in (10,20,30,40,50,n-1)),np.median([z[m] for z in LC[12:]]),v.size,v[:10].sum()/v.sum(),v[:100].sum()/v.sum()))
    z=np.array([SD[k][m] for k in range(n)]); print('   ONE-SIDED: largest a/g ALL cycles %.2e at cycle %d, rms (>=12) %.2e | JUDGED, larger of the two: %.2e'%(z[:,1].max(),z[:,1].argmax(),rms(z[12:,0]),max(z[:,1].max(),s[:,1].max())))
    print('   rms v:',' '.join('%.1e'%x for x in s[::4,2]),'\n   largest a/g:',' '.join('%.0e'%x for x in s[:,1]))
