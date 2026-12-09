# band power of v_r below r = 7.8e11 cm per dump: KE (wedge) in: 20-28 waves per 0.349 rad; aligned (<15 deg) 8-16 cells per wave; oblique (30-60 deg) 8-50 cells; median v_phi
import sys,glob,os,numpy as np
sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
def one(f):
    f=os.path.abspath(f); o='/resnick/scratch/jingze/adv_1209/cache/'+f.strip('/').replace('/','_')+'.npy'; os.makedirs(os.path.dirname(o),exist_ok=True)
    if os.path.exists(o): return np.load(o)
    x=vett.read_bin(f); r,rf=x['_x1v'],x['_x1f']; i=np.where(r<7.8e11)[0]; v=x['velx'][:,:,i].astype(float); rho=x['dens'][:,:,i].astype(float).mean((0,1)); n3,n2=v.shape[:2]; v=v-v.mean((0,1))
    F=np.abs(np.fft.fft2(v,axes=(0,1)))**2/(n2*n3)**2; kp=np.abs(np.fft.fftfreq(n3))[:,None]; kt=np.abs(np.fft.fftfreq(n2))[None,:]; K=np.hypot(kp,kt); a=np.degrees(np.arctan2(*np.broadcast_arrays(kt,kp))); a=np.minimum(a,90-a)
    vol=0.3490658503988659*(np.cos(1.39626340159546358)-np.cos(1.74532925199432953))*np.diff(rf**3)[i]/3; W=0.5*rho*vol; P=(F*W[None,None,:]).sum(2)
    m=[(K*n2>=20)&(K*n2<28),(K>=1/16)&(K<=1/8)&(a<15),(K>=1/50)&(K<=1/8)&(a>30),K>0]; w=x['velz'].astype(float); z=np.array([x['time'],x['cycle']]+[P[q].sum() for q in m]+[np.median(w),np.median(w[:,:,i])]); np.save(o,z); return z
if __name__=='__main__':
    for a in sys.argv[1:]:
        fs=sorted(glob.glob(a)); print('#',a,'| t cycle KE_20-28 KE_aligned8-16cells KE_oblique8-50 KE_all_lateral median_vphi(all) median_vphi(base)')
        for f in fs:
            try: z=one(f); print(f"{z[0]:.5e} {int(z[1])} "+' '.join(f'{q:.5e}' for q in z[2:]))
            except Exception as e: print(f.split('/')[-1],'ERR',str(e)[:80])
