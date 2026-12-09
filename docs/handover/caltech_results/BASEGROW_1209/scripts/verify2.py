import sys,glob,numpy as np
sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
J='/resnick/groups/carnegie_poc/jingze/'
for nm,pat,r0 in(('t9l62',J+'prod_c4_1124/t9l62/bin/*hydro_w*.bin',1.9e12),('m35zams',J+'prod_c1_1124/m35zams/bin/*hydro_w*.bin',5.1e11)):
    fs=sorted(glob.glob(pat)); print(nm,len(fs),'dumps')
    for q in (0.3,0.55,0.8,1.0):
        f=fs[min(len(fs)-1,int(q*(len(fs)-1)))]; x=vett.read_bin(f); r=x['_x1v']; i=int(np.argmin(abs(r-r0))); v=x['velx'][:,:,i].astype(float); v-=v.mean(); n3,n2=v.shape
        F=np.abs(np.fft.fft2(v))**2; kp=np.abs(np.fft.fftfreq(n3))[:,None]; kt=np.abs(np.fft.fftfreq(n2))[None,:]; K=np.hypot(kp,kt); b=(K>1/14)&(K<1/5); off=np.degrees(np.arctan2(*np.broadcast_arrays(kt,kp))); off=np.minimum(off,90-off)
        e=np.arange(.03,.4,1/n2); pw=[F[(K>=a)&(K<a+1/n2)].sum() for a in e]; print(f"  {f.split('/')[-1]} t {x['time']:.4g} r {r[i]:.3e} grid {n3}x{n2} v_r rms {v.std():.3e} band(5-14 cells) rms {np.sqrt(F[b].sum())/(n2*n3):.3e} share {F[b].sum()/F.sum():.3f} peak cells/wave (>2.5,<33) {1/(e[int(np.argmax(pw))]+.5/n2):.1f} aligned {F[b&(off<15)].sum()/F[b].sum():.3f}")
