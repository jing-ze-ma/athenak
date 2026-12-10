# t9l62: aligned 5-16 cell band of v_r, KE at r < 2.2e12 cm; aligned 8-16; oblique (30-60 deg) 8-50 cells; v_r rms in the bottom 10 cells and its < 5 cell part; convection zone v_r rms (2.7e12-4.3e12, density weighted)
import sys,glob,os,numpy as np
sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
def one(f):
    f=os.path.abspath(f); o='/resnick/scratch/jingze/cand_1209/cache/'+f.strip('/').replace('/','_')+'.t9.npy'; os.makedirs(os.path.dirname(o),exist_ok=True)
    if os.path.exists(o): return np.load(o)
    x=vett.read_bin(f); r,rf=x['_x1v'],x['_x1f']; hd=open(f,'rb').read(90000).decode('latin1').split('\n'); q=lambda s:[float(l.split('=')[1].split('#')[0]) for l in hd if l.split('=')[0].strip()==s][0]; om=(np.cos(q('x2min'))-np.cos(q('x2max')))*(q('x3max')-q('x3min'))
    i=np.where(r<2.2e12)[0]; v=x['velx'][:,:,i].astype(float); rho=x['dens'][:,:,i].astype(float).mean((0,1)); v=v-v.mean((0,1)); n3,n2=v.shape[:2]; F=np.abs(np.fft.fft2(v,axes=(0,1)))**2/(n2*n3)**2; K=np.hypot(np.abs(np.fft.fftfreq(n3))[:,None],np.abs(np.fft.fftfreq(n2))[None,:]); a=np.degrees(np.arctan2(*np.broadcast_arrays(np.abs(np.fft.fftfreq(n2))[None,:],np.abs(np.fft.fftfreq(n3))[:,None]))); a=np.minimum(a,90-a)
    P=(F*(0.5*rho*om*np.diff(rf**3)[i]/3)).sum(2); al=a<15; b=lambda lo,hi:(K>=1/hi)&(K<=1/lo); w=F[:,:,:10]; c=(r>2.7e12)&(r<4.3e12); R=x['dens'][...,c].astype(float)
    z=np.array([x['time'],x['cycle'],P[b(5,16)&al].sum(),P[b(8,16)&al].sum(),P[b(8,50)&(a>30)].sum(),P[K>0].sum(),np.sqrt(w.sum()/10),np.sqrt(w[K>1/5].sum()/10),np.sqrt((R*x['velx'][...,c].astype(float)**2).sum()/R.sum()),np.median(x['velz'])]); np.save(o,z); return z
for a in sys.argv[1:]:
    print('#',a,'| t cycle KE_aligned5-16 KE_aligned8-16 KE_oblique8-50 KE_all wall_vr_rms wall_<5cells conv_vr_rms median_vphi')
    for f in sorted(glob.glob(a)):
        z=one(f); print(f'{z[0]:.5e} {int(z[1])} '+' '.join(f'{q:.4e}' for q in z[2:]))
