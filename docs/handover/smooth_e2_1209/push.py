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
FA,FB=G(A,'vet_e'),G(B,'vet_e'); n=min(len(FA),len(FB)); V=0.; SD={}; T0=None; S=[]; rms=lambda x:np.sqrt((x**2).mean())
def one(i):
    a,_,ta=rd(FA[i]); b,_,tb=rd(FB[i]); a=list(a.values())[0]; b=list(b.values())[0]; assert abs(ta-tb)<1e-4*max(tb,1)
    o=side(a-b); SD[i]=[(rms(o[...,z]),o[...,z].max()) for *_,z in Bn]; return force(a-b),(a/b-1)[1:-1,2:-2],force(b),tb
with TP(6) as ex:
    for q,(f,de,fr,t) in enumerate(ex.map(one,range(n))):
        dt=0 if T0 is None else t-T0; T0=t; V=V+f*g*dt; FR=fr
        S.append([t]+[[rms(f[...,i]),abs(f[...,i]).max(),rms(V[...,i]),abs(V[...,i]).max(),rms(de[...,i]),abs(f[...,i].mean((1,2))).max()] for _,_,i in Bn])
c=lambda w,k:w[k][1:-1,2:-2]
for m,(lo,hi,i) in enumerate(Bn):
    s=np.array([x[m+1] for x in S]); t=np.array([x[0] for x in S]); k=slice(12,None); u=np.arange(n)
    sl=[np.polyfit(np.log(u[a:b]),np.log(s[a:b,2]),1)[0] for a,b in ((5,20),(20,n))]
    dv=np.array([c(wA,x)-c(wB,x) for x in ('vely','velz')])[...,i]; rv=np.array([c(wB,x)-c(w0,x) for x in ('vely','velz')])[...,i]; gi=g[i]
    print('tau %g-%g shells %d-%d: dE/E rms %.1e | false a/g rms(cyc>=12) %.2e largest %.2e (last cyc %.2e) | v/cycle rms %.2e cm/s | sum v: rms %.2e largest %.2e at end, slope %.2f (5-20) %.2f (20-) | real: E-force/g rms %.2e largest %.2e, gas dv/T/g rms %.2e | GAS dv A-B rms %.2e largest %.2e cm/s = /T/g rms %.2e largest %.2e; real dv rms %.2e'%(lo,hi,i[0],i[-1],rms(s[k,4]),rms(s[k,0]),s[k,1].max(),s[-1,1],rms(s[k,0])*gi.mean()*np.diff(t).mean(),s[-1,2],s[-1,3],sl[0],sl[1],rms(FR[...,i]),abs(FR[...,i]).max(),rms(rv/gi)/tB,rms(dv),abs(dv).max(),rms(dv/gi)/tB,abs(dv/gi).max()/tB,rms(rv)))
fa=rd(G(A,'vet_face')[-1])[0]; fb=rd(G(B,'vet_face')[-1])[0]; e=list(rd(FB[-1])[0].values())[0]
LF=force(list(rd(FA[-1])[0].values())[0]-e)
for lo,hi,i in Bn:
    u=np.array([.34*(fa[k]-fb[k])[1:-1,2:-2]/2.99792e10/g for k in ('vet_fx2','vet_fx3')])[...,i]; v=LF[...,i]; print('  LAST CYCLE tau %g-%g: false force rms/g from grad E %.2e, from the dumped lateral flux (kappa .34) %.2e, ratio %.2f %s'%(lo,hi,rms(v),rms(u),rms(v)/max(rms(u),1e-99),'' if .7<rms(v)/max(rms(u),1e-99)<1.3 else 'ESTIMATE ONLY'))
print('face: fx1/E at i=330 %.3e'%(fb['vet_fx1'][...,330]/e[...,330]).mean())
for lo,hi,i in Bn: print('  last-cycle face flux, tau %g-%g: |d fx2|,|d fx3| rms over |fx1| mean %.2e, real %.2e'%(lo,hi,np.sqrt(((fa['vet_fx2']-fb['vet_fx2'])[...,i]**2+(fa['vet_fx3']-fb['vet_fx3'])[...,i]**2).mean()/2)/abs(fb['vet_fx1'][...,i]).mean(),np.sqrt((fb['vet_fx2'][...,i]**2+fb['vet_fx3'][...,i]**2).mean()/2)/abs(fb['vet_fx1'][...,i]).mean()))
