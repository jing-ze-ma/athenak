# bottom 10 radial cells: v_r rms (lateral mean removed) per dump, v_h rms, spectrum split by cells per wave, correlation of the v_r pattern with the previous dump (non-oscillating growth -> near +1)
import sys,glob,numpy as np
sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
for a in sys.argv[1:]:
    print('#',a,'| t cycle v_r_rms[0-9] v_r_rms[cell 0] [cell 4] [cell 9] v_h_rms[0-9] share(<8 cells) share(8-16) share(16-64) share(>64) aligned8-16 corr_prev'); old=None
    for f in sorted(glob.glob(a)):
        x=vett.read_bin(f); v=x['velx'][:,:,:10].astype(float); v-=v.mean((0,1)); h=[x[k][:,:,:10].astype(float) for k in('vely','velz')]; h=np.sqrt(sum((q-q.mean((0,1)))**2 for q in h).mean()); n3,n2=v.shape[:2]; F=(np.abs(np.fft.fft2(v,axes=(0,1)))**2).sum(2); kp=np.abs(np.fft.fftfreq(n3))[:,None]; kt=np.abs(np.fft.fftfreq(n2))[None,:]; K=np.hypot(kp,kt); g=np.degrees(np.arctan2(*np.broadcast_arrays(kt,kp))); g=np.minimum(g,90-g); T=F.sum()
        b=lambda lo,hi:F[(K>lo)&(K<=hi)].sum()/T; band=(K>1/16)&(K<=1/8); c=float('nan') if old is None else (v*old).sum()/np.sqrt((v**2).sum()*(old**2).sum()); old=v
        print(f"{x['time']:.5e} {x['cycle']} {v.std():.4e} "+' '.join(f'{v[:,:,j].std():.4e}' for j in(0,4,9))+f" {h:.4e} {b(1/8,9):.3f} {b(1/16,1/8):.3f} {b(1/64,1/16):.3f} {b(0,1/64):.3f} {F[band&(g<15)].sum()/F[band].sum():.3f} {c:+.3f}")
