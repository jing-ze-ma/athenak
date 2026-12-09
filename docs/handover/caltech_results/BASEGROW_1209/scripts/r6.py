# shell means, fluxes, wave flux share, photosphere (tau_R=1, docfig_1125/p1.py definition) per dump
import numpy as np,os,sys,re,time
from multiprocessing import Pool
G='/resnick/groups/carnegie_poc/jingze/'; O='/resnick/scratch/jingze/basegrow_1209/red6/'; SIG=5.670374419e-5
TF=G+'fresh_prod_1120/tables/rosseland_mesakap_gs98_x0.70_z0.02.txt'; TV=None
def tab():
    global TV
    if TV is None: TV=np.array([float(x) for x in open(TF) if x.strip() and x[0]!='#'][:217*421]).reshape(217,421)
    return TV
def kap(rho,T):
    V=tab(); x=np.clip((np.log10(np.maximum(T,1))-2.6)/.025,0,216-1e-6); y=np.clip((np.log10(np.maximum(rho,1e-30))+21)/.05,0,420-1e-6); i=x.astype(np.int32);j=y.astype(np.int32);fx=x-i;fy=y-j
    return 10**((1-fx)*(1-fy)*V[i,j]+fx*(1-fy)*V[i+1,j]+(1-fx)*fy*V[i,j+1]+fx*fy*V[i+1,j+1])
def rd(p,nv):
    f=open(p,'rb'); f.readline(); n=int(f.readline().split(b'=')[-1]); par={}
    for _ in range(n-1):
        k,v=f.readline().decode().split('='); par[k.strip()]=v.strip()
    f.readline(); NV=len(f.readline().split()[1:]); off=int(f.readline().split(b'=')[-1]); dk=f.read(off).decode('latin1'); size=os.fstat(f.fileno()).st_size; g=lambda q:float(re.findall(r'^\s*'+q+r'\s*=\s*([^\s#]+)',dk,re.M)[0]); n1,n2,n3=[int(g(f'nx{d}')) for d in(1,2,3)]; o=np.zeros((nv,n3,n2,n1),np.float32)
    while f.tell()<size:
        ind=np.frombuffer(f.read(24),np.int32); lx=np.frombuffer(f.read(16),np.int32); f.read(48); m=[int(ind[2*q+1]-ind[2*q]+1) for q in range(3)]; x=np.frombuffer(f.read((2*sum(m)+3)*8)); N=m[0]*m[1]*m[2]
        a=np.fromfile(f,np.float32,nv*N).reshape(nv,m[2],m[1],m[0]); f.seek((NV-nv)*N*4,1); o[:,lx[2]*m[2]:(lx[2]+1)*m[2],lx[1]*m[1]:(lx[1]+1)*m[1],lx[0]*m[0]:(lx[0]+1)*m[0]]=a
    return float(par['time']),int(par['cycle']),x[:n1+1],x[n1+1:2*n1+1],o,[g(q) for q in('x2min','x2max','x3min','x3max','arad','temp_unit_kelvin','implicit_flux_x1min')]
def one(a):
    d,b,tag,k,rb=a; out=f'{O}{tag}_{k:05d}.npz'
    if os.path.exists(out): return
    try:
        t,c,xf,xv,h,par=rd(f'{d}/bin/{b}.hydro_w.{k:05d}.bin',5); _,c2,_,_,v,_=rd(f'{d}/bin/{b}.vet.{k:05d}.bin',2); assert c==c2
        n3,n2,n1=h.shape[1:]; th=np.linspace(par[0],par[1],n2+1); w=np.cos(th[:-1])-np.cos(th[1:]); w=(w/w.sum()/n3)
        m=lambda q:np.einsum('kji,j->i',q,w,dtype=np.float64,optimize=True); rho,vr,vt,vp,e=h; E,F=v; R=dict(t=t,cyc=c,xf=xf,xv=xv,par=par); p=e*np.float32(2/3); Tk=p/rho*np.float32(par[5]); H=2.5*p+4/3*E
        R['rho']=m(rho);R['p']=m(p);R['E']=m(E);R['F']=m(F);R['T']=m(Tk);R['mr']=m(rho*vr);R['vr']=m(vr);R['vr2']=m(vr*vr);R['vh2']=m(vt*vt+vp*vp);R['ker']=m(.5*rho*vr*vr);R['keh']=m(.5*rho*(vt*vt+vp*vp))
        R['H']=m(H);R['Hv']=m(H*vr);R['Ev']=m(E*vr);R['Fk']=m(.5*rho*vr*(vr*vr+vt*vt+vp*vp)); R['s']=m(np.log(np.maximum(Tk,1.)**1.5/rho)+4*E/3/p); del H
        # aligned 5-16 cell flux, r<rb
        I=np.flatnonzero(xv<rb); Q=lambda q:np.asarray(q[:,:,I],float); r0,v0,e0,E0=Q(rho),Q(vr),Q(e),Q(E); z=lambda q:np.fft.fft2(q-q.mean((0,1)),axes=(0,1))/(n2*n3); fr,fv,fH=z(r0),z(v0),z(2.5*e0/1.5+4/3*E0); rm=r0.mean((0,1)); Hm=(2.5*e0/1.5+4/3*E0).mean((0,1)); C=(fv.conj()*(fH-Hm/rm*fr)).real
        k3=abs(np.fft.fftfreq(n3))[:,None];k2=abs(np.fft.fftfreq(n2))[None]; kc=np.hypot(k3,k2); an=np.degrees(np.arctan2(k3+0*kc,k2+0*kc)); bd=(kc>=1/16.5)&(kc<.2); al=(an<15)|(an>75); R['Qal']=C[bd&al].sum(0);R['Qall']=C.sum((0,1));R['Qhi']=C[kc>.02].sum(0); R['Val']=(abs(fv)**2)[bd&al].sum(0);R['Vband']=(abs(fv)**2)[bd].sum(0); del fr,fv,fH,C,r0,v0,e0,E0
        # photosphere
        dt=kap(rho,Tk)*rho*np.diff(xf).astype(np.float32); tau=np.cumsum(dt[...,::-1],-1)[...,::-1]-.5*dt; R['kap']=m(dt)/R['rho']/np.diff(xf); ab=tau<1; q=np.argmax(~ab[...,::-1],-1); ok=(~ab).any(-1)&(q>0); ib=np.clip(n1-1-q,0,n1-2); g=lambda Z,i:np.take_along_axis(Z,i[...,None],-1)[...,0]; W=np.clip((g(tau,ib)-1)/np.maximum(g(tau,ib)-g(tau,ib+1),1e-30),0,1); at=lambda Z:g(Z,ib)+(g(Z,ib+1)-g(Z,ib))*W; f=at(F-4/3*E*vr)
        R['pv']=np.where(ok,at(vr)/1e5,np.nan).astype(np.float32);R['pvt']=np.where(ok,at(vt)/1e5,np.nan).astype(np.float32);R['pte']=np.where(ok&(f>0),(np.maximum(f,1e-30)/SIG)**.25,np.nan).astype(np.float32);R['pr']=np.where(ok,xv[ib]+(xv[ib+1]-xv[ib])*W,np.nan); np.savez(out,**R)
    except Exception as x: print(tag,k,repr(x),flush=True)
S='/resnick/scratch/jingze/'
RUN=[(G+'prod_c4_1124/t9l62','t9l62','t9',2,2.4e12),(G+'prod_c1_1124/m35mms','m35mms','mmO',2,7.9e11),(G+'lumr_1130/m35mms','m35mms','mmO',2,7.9e11),(S+'prodc_1207/m35mms','m35mms','mmC',2,7.9e11),(G+'prodc_1207/m35mms','m35mms','mmC',2,7.9e11),(G+'prod_c1_1124/m35zams','m35zams','zams',4,5.1e11),(G+'lumr_1130/m35zams','m35zams','zams',4,5.1e11),(G+'prod_mlt_1125/t9mlt','t9l62','t9mlt',3,2.4e12),(G+'wbptot_1129/long/t9mlt/F','t9l62','t9mlt',3,2.4e12)]
if __name__=='__main__':
    with Pool(int(sys.argv[1])) as P:
        for d,b,tag,s,rb in RUN:
            ks=sorted(int(f.split('.')[2]) for f in os.listdir(d+'/bin') if '.hydro_w.' in f); t0=time.time(); P.map(one,[(d,b,tag,k,rb) for k in ks if k%s==0],chunksize=1); print('DONE',tag,round(time.time()-t0),flush=True)
