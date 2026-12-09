import numpy as np,glob
from n2 import prof
B='/resnick/scratch/jingze/basegrow_1209/red2/'
def L(tg,k): return np.load(f'{B}{tg}/{k:05d}.npz')
z0=L('C0',0); p0=prof(z0); out=['# mean state against t = 0 (shell means): relative change of rho, T, change of entropy s (k_B per mean particle), N^2/N^2(0)']
for tg,k in (('C0',48),('C0',144),('C0',240),('C0',288),('C',336),('C',384),('C',432),('C',480),('O',240),('O',336),('O',480),('O',560),('O',664)):
    z=L(tg,k); p=prof(z); out.append(f"{'old' if tg=='O' else 'C'} t={float(z['t']):.3e} "+' | '.join(f"r={p['r'][i]/1e11:.2f}: drho {z['rho'][i]/z0['rho'][i]-1:+.1e} dT {p['T'][i]/p0['T'][i]-1:+.1e} ds {p['s'][i]-p0['s'][i]:+.1e} N2 {np.mean(p['N2'][i-2:i+3])/np.mean(p0['N2'][i-2:i+3]):.3f} (F_gas+rad,conv)/F0 {(z['Fh'][i]-z['mr'][i]/z['rho'][i]*z['h'][i])/(1.8587122274e14*(6.74635e11/z['xv'][i])**2):+.3f}" for i in(6,20,36,52)))
print('\n'.join(out)); open('/resnick/scratch/jingze/basegrow_1209/out/mean_drift.txt','w').write('\n'.join(out)+'\n')
kp=np.r_[0:33,-32:0]; kt=np.arange(33)
for tg,k in (('C0',120),('C0',240),('C',352),('C',480)):
    z=L(tg,k); P=abs(z['g_vr'][:,:,36])**2; P[:,1:]*=2; kh=np.hypot(kp[:,None],kt[None]); q=(kh>=19)&(kh<28); a=np.degrees(np.arctan2(abs(kp[:,None]),kt[None]*1.)); e=[P[q&(a>=x)&(a<x+15.01)].sum()/P[q].sum() for x in range(0,90,15)]; cnt=[(q&(a>=x)&(a<x+15.01)).sum() for x in range(0,90,15)]
    print(f"{tg} t={float(z['t']):.2e} share of kh 19-28 power by angle from the theta axis, 15 deg bins (isotropic 0.167):",' '.join(f'{x:.2f}' for x in e),'| max single mode',f'{(P*q).max()/P[q].sum():.2f}')
for tg,k in(('C0',240),('C',400)):
    m=L(tg,k)['map'][...,4]; e=(m**2); print(tg,k,'vr^2 mean by theta block of 32 cells',np.round(e.mean(0).reshape(8,32).mean(1)/e.mean(),2),'phi',np.round(e.mean(1).reshape(8,32).mean(1)/e.mean(),2),'rows next to the theta seam/MB face',np.round(e.mean(0)[[0,1,126,127,128,129,254,255]]/e.mean(),2),'phi',np.round(e.mean(1)[[0,1,126,127,128,129,254,255]]/e.mean(),2))
