import sys,glob,numpy as np
sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
B='/resnick/scratch/jingze/adv_1209/runs/'; D={a:sorted(glob.glob(f'{B}{a}_m/bin/*hydro_w*.bin')) for a in('A0','A1')}
print('# t | per arm: v_r rms (cm/s), density-weighted per shell range: 7.8-8.6e11 (stable above the wave), 8.84-9.2e11 (convection), 9.2-9.6e11 (photosphere) | short waves < 8 cells at the wall, v_r rms | mean rho change at 7.1e11 and 9.0e11, A1/A0-1')
for f0,f1 in zip(D['A0'],D['A1']):
    o=[];keep=[]
    for f in(f0,f1):
        x=vett.read_bin(f); r=x['_x1v']; rho=x['dens'].astype(float); v=x['velx'].astype(float); s=[]
        for lo,hi in((7.8e11,8.6e11),(8.84e11,9.2e11),(9.2e11,9.6e11)):
            q=(r>lo)&(r<hi); s.append(np.sqrt((rho[...,q]*v[...,q]**2).sum()/rho[...,q].sum()))
        w=v[:,:,:10]-v[:,:,:10].mean((0,1)); F=np.abs(np.fft.fft2(w,axes=(0,1)))**2/(w.shape[0]*w.shape[1])**2; K=np.hypot(np.abs(np.fft.fftfreq(w.shape[0]))[:,None],np.abs(np.fft.fftfreq(w.shape[1]))[None,:]); s.append(np.sqrt(F[K>1/8].sum()/10)); o.append((x['time'],s)); keep.append((rho.mean((0,1)),v,r))
    i=[int(np.argmin(abs(keep[0][2]-z))) for z in(7.1e11,9.0e11)]; print(f"{o[0][0]:.5e} {o[1][0]:.5e} | "+' '.join(f'{a:.4e}/{b:.4e}' for a,b in zip(o[0][1][:3],o[1][1][:3]))+f" | {o[0][1][3]:.3e}/{o[1][1][3]:.3e} | "+' '.join(f'{keep[1][0][j]/keep[0][0][j]-1:+.2e}' for j in i))
