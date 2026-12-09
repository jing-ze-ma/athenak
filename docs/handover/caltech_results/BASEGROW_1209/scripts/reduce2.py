# per-dump reduction: shell moments + low lateral Fourier modes (theta, phi both periodic)
import numpy as np,sys,os,glob,time
from multiprocessing import Pool
G='/resnick/groups/carnegie_poc/jingze/'; B='/resnick/scratch/jingze/basegrow_1209/red2/'
NI=336; K=9   # modes |k|<K
CV=1.5; AR=2.3619941258e-47
def rd(p,nv):
    f=open(p,'rb'); f.readline(); n=int(f.readline().split(b'=')[-1]); par={}
    for _ in range(n-1):
        k,v=f.readline().decode().split('='); par[k.strip()]=v.strip()
    f.readline(); names=f.readline().split()[1:]; off=int(f.readline().split(b'=')[-1]); f.seek(off,1)
    size=os.fstat(f.fileno()).st_size; o=np.zeros((nv,256,256,NI),np.float32)
    while f.tell()<size:
        ind=np.frombuffer(f.read(24),np.int32); lx=np.frombuffer(f.read(16),np.int32); f.read(48)
        n1,n2,n3=[int(ind[2*q+1]-ind[2*q]+1) for q in range(3)]
        x=np.frombuffer(f.read((2*(n1+n2+n3)+3)*8)); 
        a=np.fromfile(f,np.float32,n1*n2*n3*nv).reshape(nv,n3,n2,n1); f.seek((len(names)-nv)*n1*n2*n3*4,1)
        o[:,lx[2]*n3:(lx[2]+1)*n3,lx[1]*n2:(lx[1]+1)*n2]=a
    return float(par['time']),int(par['cycle']),x[:n1+1],x[n1+1:2*n1+1],o
th=np.linspace(1.39626340159546358,1.74532925199432953,257); W=(np.cos(th[:-1])-np.cos(th[1:])); W=(W/W.sum()/256)[None,:,None]
def av(q): return (q*W).sum((0,1),dtype=np.float64)
def one(a):
    d,tag,k=a; out=f'{B}{tag}/{k:05d}.npz'
    if os.path.exists(out): return
    try:
        t,c,xf,xv,h=rd(f'{d}/m35mms.hydro_w.{k:05d}.bin',5); t2,c2,_,_,v=rd(f'{d}/m35mms.vet.{k:05d}.bin',2)
        assert c==c2
        h=h.astype(np.float64); rho,vr,vt,vp,e=h; E,F=v.astype(np.float64); p=e/CV; T=p/rho; pr=E/3; pt=p+pr
        R={'t':t,'cyc':c,'xf':xf,'xv':xv}; m=lambda n,q:R.__setitem__(n,av(q))
        m('rho',rho);m('p',p);m('T',T);m('E',E);m('F',F);m('mr',rho*vr)
        m('ker',.5*rho*vr**2);m('ket',.5*rho*vt**2);m('kep',.5*rho*vp**2);m('vr',vr);m('vr2',vr**2);m('vt2',vt**2);m('vp2',vp**2)
        # fluxes: enthalpy (gas+rad), KE
        m('Fh',vr*(2.5*p+4*pr)); m('h',2.5*p+4*pr); m('Fk',.5*rho*vr*(vr**2+vt**2+vp**2)); m('aT4',AR*T**4)
        for n,q in(('rho',rho),('T',T),('pt',pt),('F',F),('E',E)):
            q0=R['p']+R['E']/3 if n=='pt' else R[n]; dq=q-q0; m('v_'+n,dq*vr); m('s_'+n,dq**2)
        for n,q in(('vr',vr),('vt',vt),('vp',vp),('rho',rho),('T',T),('E',E),('pt',pt),('F',F)):
            f=np.fft.fft2(q-q.mean((0,1)),axes=(0,1))/65536; ix=np.r_[0:K,-K+1:0]
            R['f_'+n]=f[np.ix_(ix,range(K))].astype(np.complex64)   # [kphi (signed), ktheta>=0, r]; negative ktheta = conj
            if n=='vr': # power at all kh for KE-weighted spectrum, per radius
                P=np.abs(f)**2; kk=np.fft.fftfreq(256,1/256); kh=np.rint(np.hypot(*np.meshgrid(kk,kk))).astype(int)
                R['Pvr']=np.array([np.bincount(kh.ravel(),P[:,:,i].ravel(),minlength=182) for i in range(0,NI,4)])
        ix=np.r_[0:33,-32:0]
        for n,q in (('vr',vr),('vt',vt),('vp',vp),('rho',rho),('p',p),('E',E),('F',F)):
            R['g_'+n]=(np.fft.fft2(q[:,:,:140],axes=(0,1))[np.ix_(ix,range(33))]/65536).astype(np.complex64)
        R['map']=np.float32(vr[:,:,[0,3,10,20,40,80,120]]); np.savez(out,**R)
        # correct layout note: arrays are (phi,theta,r)
    except Exception as x: print(tag,k,repr(x),flush=True)
if __name__=='__main__':
    J=[]
    for d,tag in((G+'prodc_1207/m35mms/bin','C0'),('/resnick/scratch/jingze/prodc_1207/m35mms/bin','C'),(G+'prod_c1_1124/m35mms/bin','O'),(G+'lumr_1130/m35mms/bin','O')):
        ks=sorted(int(f.split('.')[2]) for f in os.listdir(d) if '.hydro_w.' in f); J+=[(d,tag,k) for k in ks]
    st=int(sys.argv[1]); J=sorted(J,key=lambda j:(0 if j[2]%8==0 else 1 if j[2]%2==0 else 2,j[2]))
    t=time.time()
    with Pool(int(sys.argv[2])) as P:
        for i,_ in enumerate(P.imap_unordered(one,J)): 
            if i%20==0: print(i,len(J),round(time.time()-t),flush=True)
