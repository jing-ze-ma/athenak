# lateral density contrast in the first 6 radial cells: rms per cell; part in modes 1-10 (waves per domain side); part below 16 cells; correlation of cell 0's drho/rho pattern (all modes / modes 1-10) with the first dump of the set and with the previous dump
import sys,glob,numpy as np
sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
def low(d,n=10.5):
    F=np.fft.fft2(d); k=np.hypot((np.fft.fftfreq(d.shape[0])*d.shape[0])[:,None],(np.fft.fftfreq(d.shape[1])*d.shape[1])[None,:]); F[(k>n)|(k<.5)]=0; return np.fft.ifft2(F).real
co=lambda a,b:(a*b).sum()/np.sqrt((a*a).sum()*(b*b).sum()+1e-300)
for s in sys.argv[1:]:
    nm,g=s.split('=',1); print('##',nm,'| t | drho/rho rms cells 0 1 2 3 4 5 | cell 0: modes1-10, rest | cell 2: modes1-10 | dT/T rms cell 0 | pattern of cell 0 vs first dump: all, modes1-10 | vs previous: all, modes1-10 | v_r rms cell 0, 2'); a0=p0=None
    for f in sorted(sum((glob.glob(q) for q in g.split(',')),[]),key=lambda f:vett.read_bin(f)['time'] if False else f.split('/')[-3]*0+f.split('.')[-2]):
        x=vett.read_bin(f); R=x['dens'][:,:,:6].astype(float); d=R/R.mean((0,1))-1; T=x['eint'][:,:,0]/x['dens'][:,:,0].astype(float); T=T/T.mean()-1; l0=low(d[:,:,0]); l2=low(d[:,:,2]); v=x['velx'][:,:,:3].astype(float)
        if a0 is None: a0,al=d[:,:,0].copy(),l0.copy(); c=(float('nan'),)*2
        else: c=(co(d[:,:,0],p0),co(l0,pl))
        print(f"{x['time']:.5e} | "+' '.join(f'{d[:,:,i].std():.3e}' for i in range(6))+f" | {l0.std():.3e} {(d[:,:,0]-l0).std():.3e} | {l2.std():.3e} | {T.std():.3e} | {co(d[:,:,0],a0):+.2f} {co(l0,al):+.2f} | {c[0]:+.2f} {c[1]:+.2f} | {v[:,:,0].std():.2e} {v[:,:,2].std():.2e}"); p0,pl=d[:,:,0].copy(),l0.copy()
