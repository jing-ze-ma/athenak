# lateral spectra of v_r below 7.87e11 cm in the resolution-test runs (hydro_w only)
import numpy as np,os,sys
from multiprocessing import Pool
G='/resnick/groups/carnegie_poc/jingze/'
def rd(p,n1,nl):
    f=open(p,'rb'); f.readline(); n=int(f.readline().split(b'=')[-1]); par={}
    for _ in range(n-1):
        k,v=f.readline().decode().split('='); par[k.strip()]=v.strip()
    f.readline(); nv=len(f.readline().split()[1:]); off=int(f.readline().split(b'=')[-1]); f.seek(off,1); size=os.fstat(f.fileno()).st_size; o=np.zeros((2,nl,nl,n1),np.float32); ls=int(par['size of location'])
    while f.tell()<size:
        ind=np.frombuffer(f.read(24),np.int32); lx=np.frombuffer(f.read(16),np.int32); f.read(6*ls); m=[int(ind[2*q+1]-ind[2*q]+1) for q in range(3)]
        x=np.frombuffer(f.read((2*sum(m)+3)*ls),np.float64 if ls==8 else np.float32) if par.get('coordinate arrays')=='1' else None
        N=m[0]*m[1]*m[2]; a=np.fromfile(f,np.float32,2*N).reshape(2,m[2],m[1],m[0]); f.seek((nv-2)*N*4,1); o[:,lx[2]*m[2]:(lx[2]+1)*m[2],lx[1]*m[1]:(lx[1]+1)*m[1]]=a
    return float(par['time']),x,m[0],o
def one(a):
    d,n1,nl,w,k,b=a
    try:
        t,x,m,o=rd(f'{G}{d}/bin/m35mms.hydro_w.{k:05d}.bin',n1,nl); xv=x[n1+1:2*n1+1]; s=n1//336; I=range(0,120*s,2*s); v=o[1][:,:,I].astype(float); rho=o[0][:,:,I].mean((0,1),dtype=float); xf=x[:n1+1]
        P=abs(np.fft.fft2(v,axes=(0,1))/nl**2)**2; kk=np.fft.fftfreq(nl,1/nl)*0.34906585/w; kh=np.rint(np.hypot(*np.meshgrid(kk,kk))).astype(int)
        V=np.array([(xf[min(i+2*s,n1)]**3-xf[i]**3)/3 for i in I])*w*w; S=np.array([np.bincount(kh.ravel(),P[:,:,i].ravel(),minlength=130)[:130]*.5*rho[i]*V[i] for i in range(len(I))])
        return t,S,np.array([xv[i] for i in I])
    except Exception as e: print(d,k,repr(e),flush=True); return None
if __name__=='__main__':
    R={'W05':('hllres_1127/W05',336,64,.1745329252),'W1':('hllres_1127/W1',336,128,.1745329252),'W2':('hllres_1127/W2',336,256,.1745329252),'W1R2':('hllres_1127/W1R2',672,128,.1745329252),'W1E':('hllres_1127/W1E',336,128,.1745329252),'W1L':('hllres2_1127/W1L',336,128,.1745329252),'M35C':('m35c_1126/M35C',336,128,.34906585)}
    with Pool(8) as pool:
        for n,(d,n1,nl,w) in R.items():
            ks=sorted(int(f.split('.')[2]) for f in os.listdir(G+d+'/bin') if '.hydro_w.' in f); ks=ks[::2] if len(ks)>100 else ks
            Q=[q for q in pool.map(one,[(d,n1,nl,w,k,0) for k in ks]) if q]; np.savez(f'/resnick/scratch/jingze/basegrow_1209/res_{n}.npz',t=[q[0] for q in Q],S=np.array([q[1] for q in Q]),r=Q[0][2]); print(n,'done',len(Q),flush=True)
