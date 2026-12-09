# other stars: lateral v_r spectra in cycles per CELL x angle from the grid axes, per radius and time
import numpy as np,os,sys,re,time
from multiprocessing import Pool
G='/resnick/groups/carnegie_poc/jingze/'; O='/resnick/scratch/jingze/basegrow_1209/red4/'
NB=50  # bins of 0.01 cycles/cell
def rd(p):
    f=open(p,'rb'); f.readline(); n=int(f.readline().split(b'=')[-1]); par={}
    for _ in range(n-1):
        k,v=f.readline().decode().split('='); par[k.strip()]=v.strip()
    f.readline(); nv=len(f.readline().split()[1:]); off=int(f.readline().split(b'=')[-1]); dk=f.read(off).decode('latin1'); size=os.fstat(f.fileno()).st_size; ls=int(par['size of location']); vs=int(par['size of variable']); vt=np.float64 if vs==8 else np.float32
    g=lambda q:float(re.findall(r'^\s*'+q+r'\s*=\s*([^\s#]+)',dk,re.M)[0]); n1,n2,n3=[int(g(f'nx{d}')) for d in(1,2,3)]; assert 'layer_f' not in dk
    xe=np.linspace(g('x1min'),g('x1max'),n1+1); xu=np.r_[xe,.5*(xe[1:]+xe[:-1])]
    o=np.zeros((3,n3,n2,n1),np.float32)
    while f.tell()<size:
        ind=np.frombuffer(f.read(24),np.int32); lx=np.frombuffer(f.read(16),np.int32); f.read(6*ls); m=[int(ind[2*q+1]-ind[2*q]+1) for q in range(3)]
        x=np.frombuffer(f.read((2*sum(m)+3)*ls),np.float64 if ls==8 else np.float32) if par.get('coordinate arrays')=='1' else xu; N=m[0]*m[1]*m[2]; s=(slice(lx[2]*m[2],(lx[2]+1)*m[2]),slice(lx[1]*m[1],(lx[1]+1)*m[1]),slice(lx[0]*m[0],(lx[0]+1)*m[0]))
        a=np.fromfile(f,vt,2*N); o[(slice(0,2),)+s]=a.reshape(2,m[2],m[1],m[0]); f.seek((nv-3)*N*vs,1); o[(2,)+s]=np.fromfile(f,vt,N).reshape(m[2],m[1],m[0])
    return float(par['time']),int(par['cycle']),x[:n1+1],x[n1+1:2*n1+1],o,[g(q) for q in('x2min','x2max','x3min','x3max','arad','temp_unit_kelvin')]+[float((re.findall(r'^\s*(?:star|he)_gm\s*=\s*([^\s#]+)',dk,re.M) or [0])[0])]
def one(a):
    d,b,tag,k,st=a; out=f'{O}{tag}_{k:05d}.npz'
    if os.path.exists(out): return
    try:
        t,c,xf,xv,o,par=rd(f'{G}{d}/bin/{b}.hydro_w.{k:05d}.bin'); n3,n2,n1=o.shape[1:]; th=np.linspace(par[0],par[1],n2+1); w=(np.cos(th[:-1])-np.cos(th[1:])); w=w/w.sum()/n3
        m=lambda q:np.einsum('kji,j->i',q,w,optimize=True); rho=m(o[0].astype(float)); e=m(o[2].astype(float)); I=np.arange(0,n1,st); v=o[1][:,:,I].astype(float)
        P=abs(np.fft.fft2(v-v.mean((0,1)),axes=(0,1))/(n2*n3))**2; k3=abs(np.fft.fftfreq(n3))[:,None]; k2=abs(np.fft.fftfreq(n2))[None]
        kc=np.hypot(k3,k2); an=np.degrees(np.arctan2(k3+np.zeros_like(kc),k2+np.zeros_like(kc))); ib=np.minimum((kc*100).astype(int),NB+20); ia=np.minimum((an/15).astype(int),5); ix=(ib*6+ia).ravel()
        S=np.array([np.bincount(ix,P[:,:,q].ravel(),minlength=(NB+21)*6) for q in range(len(I))]).reshape(len(I),NB+21,6); cnt=np.bincount(ix,minlength=(NB+21)*6).reshape(NB+21,6)
        np.savez(out,t=t,cyc=c,xf=xf,xv=xv,rho=rho,e=e,I=I,S=S,cnt=cnt,par=par,maxkc=0)
    except Exception as x: print(tag,k,repr(x),flush=True)
if __name__=='__main__':
    os.makedirs(O,exist_ok=True)
    R=[('prod_c1_1124/m35zams','m35zams','zams',6,2),('lumr_1130/m35zams','m35zams','zams',8,2),('prod_c1_1124/bsg','bsg3d','bsg',2,2),('wbptot_1129/long/bsg/F','bsg3d','bsgF',3,2),('prod_c4_1124/t9l62','t9l62','t9',5,4),('prod_mlt_1125/t9mlt','t9l62','t9mlt',5,4),('wbptot_1129/long/t9mlt/F','t9l62','t9mltF',5,4)]
    with Pool(int(sys.argv[1])) as p:
        for d,b,tag,s,st in [r for r in R if 'bsg' in r[2]]:
            ks=sorted(int(f.split('.')[2]) for f in os.listdir(G+d+'/bin') if '.hydro_w.' in f); ks=sorted(set(ks[::s]+ks[-2:]+ks[:1])); t0=time.time(); p.map(one,[(d,b,tag,k,st) for k in ks],chunksize=1); print(tag,len(ks),round(time.time()-t0),flush=True)
