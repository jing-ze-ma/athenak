import numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
B='/resnick/scratch/jingze/basegrow_1209/'
f,ax=plt.subplots(2,4,figsize=(15,7.2)); I=[0,3,10,20,40,80,120]
for a,(tg,k) in enumerate((('C0',240),('C',336),('C',400),('C',480))):
    z=np.load(f'{B}red/{tg}/{k:05d}.npz')
    for b,j in enumerate((2,4)):
        m=z['map'][...,j]; s=np.abs(m).max()*.6; im=ax[b,a].pcolormesh(np.arange(257)*20/256,80+np.arange(257)*20/256,m.T/1e5,cmap='RdBu_r',vmin=-s/1e5,vmax=s/1e5); plt.colorbar(im,ax=ax[b,a]); ax[b,a].set_title(f"v_r [km/s], t={float(z['t']):.3g} s, r={z['xv'][I[j]]/1e11:.2f}e11 cm",fontsize=9); ax[b,a].set_xlabel('phi [deg]'); ax[b,a].set_ylabel('theta [deg]')
plt.tight_layout(); plt.savefig(B+'out/map_vr_base.png',dpi=42)
