# band spectra (cycles per stored cell x angle) of v_r, rho, T and the enthalpy-flux cospectrum, all radii
import numpy as np,os,sys,re,time
from multiprocessing import Pool
G='/resnick/groups/carnegie_poc/jingze/'; O='/resnick/scratch/jingze/basegrow_1209/red5/'
def rd(p):
    f=open(p,'rb'); f.readline(); n=int(f.readline().split(b'=')[-1]); par={}
    for _ in range(n-1):
        k,v=f.readline().decode().split('='); par[k.strip()]=v.strip()
    f.readline(); nv=len(f.readline().split()[1:]); off=int(f.readline().split(b'=')[-1]); dk=f.read(off).decode('latin1'); size=os.fstat(f.fileno()).st_size; ls=int(par['size of location']); vs=int(par['size of variable']); vt=np.float64 if vs==8 else np.float32
    g=lambda q:float(re.findall(r'^\s*'+q+r'\s*=\s*([^\s#]+)',dk,re.M)[0]); n1,n2,n3=[int(g(f'nx{d}')) for d in(1,2,3)]; o=np.zeros((3,n3,n2,n1),vt); ca=par.get('coordinate arrays')=='1'; x=None
    while f.tell()<size:
        ind=np.frombuffer(f.read(24),np.int32); lx=np.frombuffer(f.read(16),np.int32); f.read(6*ls); m=[int(ind[2*q+1]-ind[2*q]+1) for q in range(3)]
        if ca: x=np.frombuffer(f.read((2*sum(m)+3)*ls),np.float64 if ls==8 else np.float32)
        N=m[0]*m[1]*m[2]; s=(slice(lx[2]*m[2],(lx[2]+1)*m[2]),slice(lx[1]*m[1],(lx[1]+1)*m[1]),slice(lx[0]*m[0],(lx[0]+1)*m[0])); a=np.fromfile(f,vt,2*N); o[(slice(0,2),)+s]=a.reshape(2,m[2],m[1],m[0]); f.seek((nv-3)*N*vs,1); o[(2,)+s]=np.fromfile(f,vt,N).reshape(m[2],m[1],m[0])
    def opt(q):
        try: return g(q)
        except Exception: return np.nan
    return float(par['time']),(x[:n1+1],x[n1+1:2*n1+1]) if ca else None,o,[opt(q) for q in('x2min','x2max','x3min','x3max','arad','temp_unit_kelvin','implicit_flux_x1min')]
def grid(d,b):
    L=[l.split() for l in open(f'{G}{d}/{b}.x1grid.txt') if l[0]!='#']; f=np.array([float(l[1]) for l in L[3:]]); v=np.array([float(l[2]) for l in L[3:] if len(l)>2]); n=len(L)-6; return f[:n+1],v[:n]
def one(a):
    d,b,tag,k,st=a; out=f'{O}{tag}_{k:05d}.npz'
    if os.path.exists(out): return
    try:
        t,x,o,par=rd(f'{G}{d}/bin/{b}.hydro_w.{k:05d}.bin'); xf,xv=x if x else grid(d,b); n3,n2,n1=o.shape[1:]; xf,xv=xf[:n1+1],xv[:n1]; I=np.arange(0,n1,st); R,V,E=[np.asarray(o[q][:,:,I],float) for q in range(3)]; rho=R.mean((0,1));e=E.mean((0,1)); fr,fv,fe=[np.fft.fft2(q-q.mean((0,1)),axes=(0,1))/(n2*n3) for q in(R,V,E)]
        p=e/1.5; T=p/rho; pr=par[4]*T**4/3; tT=fe/e-fr/rho; H=2.5*p+4*pr; Q=(fv.conj()*(2.5*fe/1.5+16*pr*tT-H/rho*fr)).real
        k3=abs(np.fft.fftfreq(n3))[:,None]; k2=abs(np.fft.fftfreq(n2))[None]; kc=np.hypot(k3,k2); an=np.degrees(np.arctan2(k3+0*kc,k2+0*kc)); ix=((kc*100).astype(int)*6+np.minimum((an/15).astype(int),5)).ravel(); b_=lambda P:np.array([np.bincount(ix,P[:,:,q].ravel(),minlength=426) for q in range(len(I))]).reshape(len(I),71,6)
        fl=np.asarray(o[2],float).mean((0,1)); rf=np.asarray(o[0],float).mean((0,1))
        np.savez(out,t=t,xf=xf,xv=xv,I=I,rho=rf,e=fl,S=b_(abs(fv)**2),Sr=b_(abs(fr/rho)**2),ST=b_(abs(tT)**2),Q=b_(Q),cnt=np.bincount(ix,minlength=426).reshape(71,6),par=par)
    except Exception as x: print(tag,k,repr(x),flush=True)
R=[('prod_c1_1124/m35zams','m35zams','zams_c1',8,2),('lumr_1130/m35zams','m35zams','zams_lumr',10,2),('prod_rc3_1124/m35zams_z3','m35zams','zams_rc3',6,2),
('prod_c1_1124/bsg','bsg3d','bsg_c1',3,2),('wbptot_1129/long/bsg/F','bsg3d','bsg_F',4,2),('prod_rc3_1124/bsg','bsg3d','bsg_rc3',4,2),('prod_ia11_1123/bsg','bsg3d','bsg_ia11',4,2),('prod_fresh_1121b/bsg','bsg3d','bsg_fresh',4,2),('bsgli_1104/prod','bsg3d','bsg_li1104',4,2),('bsgli_1014/pagerun','bsg3d','bsg_li1014',4,2),('bsgprod_1012/prod','bsg3d','bsg_1012',4,2),
('prod_c4_1124/t9l62','t9l62','t9_c4',6,3),('prod_mlt_1125/t9mlt','t9l62','t9mlt',6,3),('wbptot_1129/long/t9mlt/F','t9l62','t9mlt_F',6,3),('prod_rc3_1124/t9l62','t9l62','t9_rc3',6,3),('prod_fresh_1121b/t9l62','t9l62','t9_fresh',6,3),('prod_fresh_1121b/t9r','t9l62','t9_t9r',6,3),
('hllres_1127/W1','m35mms','mm_W1',4,4),('hllres_1127/W1E','m35mms','mm_W1E',4,4),('hllres_1127/W2','m35mms','mm_W2',4,4),('hllres_1127/W05','m35mms','mm_W05',4,4)]
if __name__=='__main__':
    with Pool(int(sys.argv[1])) as p:
        for d,b,tag,s,st in R:
            ks=sorted(int(f.split('.')[2]) for f in os.listdir(G+d+'/bin') if '.hydro_w.' in f); ks=sorted(set(ks[::s]+ks[-1:])); t0=time.time(); p.map(one,[(d,b,tag,k,st) for k in ks],chunksize=1); print('DONE',tag,len(ks),round(time.time()-t0),flush=True)
