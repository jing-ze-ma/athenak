import sys,numpy as np
sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
G='/resnick/groups/carnegie_poc/jingze/prodc_1207/m35mms/bin/'; S='/resnick/scratch/jingze/prodc_1207/m35mms/bin/'
for d,k in((G,100),(G,200),(S,335),(S,400),(S,480)):
    x=vett.read_bin(f'{d}m35mms.hydro_w.{k:05d}.bin'); r=x['_x1v']; i=int(np.argmin(abs(r-7.1e11))); v=x['velx'][:,:,i].astype(float); v-=v.mean()
    n3,n2=v.shape; w=np.hanning(n2)[None,:]; F=np.abs(np.fft.fft2(v*w))**2; kp=np.abs(np.fft.fftfreq(n3)*n3)[:,None]; kt=np.abs(np.fft.fftfreq(n2)*n2)[None,:]; K=np.hypot(kp,kt)
    b=(K>=20)&(K<=27); P=[F[(K>=a)&(K<c)].sum()/F.sum() for a,c in((0.5,5),(5,12),(12,20),(20,28),(28,60),(60,200))]; ang=np.degrees(np.arctan2(*np.broadcast_arrays(kt,kp))); off=np.minimum(ang,90-ang)
    pk=np.argmax([F[(K>=q-.5)&(K<q+.5)].sum() for q in range(1,100)])+1
    print(f"dump {k} t {x['time']:.4g} r {r[i]:.3e} v_r rms {v.std():.3e} peak K {pk} power 0.5-5,5-12,12-20,20-28,28-60,60+ {[round(float(q),3) for q in P]} | band 20-27: share within 15 deg of an axis {F[b&(off<15)].sum()/F[b].sum():.3f} (isotropic {((off<15)&b).sum()/b.sum():.3f})")
