exec(open('/resnick/scratch/jingze/cand_1209/bsgan.py').read().split("if __name__")[0])
def en(x,N2):
    o=np.zeros((4,n1))
    for q in x['_rows']:
        n3,n2,m=q['dens'].shape; i=slice(q['i0'],q['i0']+m); th=np.linspace(t1,t2,n2+1); w=(np.cos(th[:-1])-np.cos(th[1:]))[None,:,None]*dp/n3; vol=w*(rf[1:]**3-rf[:-1]**3)[i]/3; om=w.sum()*n3; R=q['dens']; rm=(R*w).sum((0,1))/om; d=R/rm-1; T=2/3*q['eint']*MK/R; Tm=(T*w).sum((0,1))/om; gg=gm[0]/rc[i]**2
        o[0,i]=(0.5*rm*(gg*d)**2/np.maximum(N2[i],1e-30)*vol).sum((0,1)); o[1,i]=(0.5*R*(q['velx']**2+q['vely']**2+q['velz']**2)*vol).sum((0,1)); o[2,i]=np.sqrt((d**2*w).sum((0,1))/om); o[3,i]=np.sqrt(((T/Tm-1)**2*w).sum((0,1))/om)
    return o
N2=prof(load('mean',0))[5]; s=slice(0,40); print('deep stable layer, cells 0-39 (20-32.5 Rsun); PE = sum 0.5 rho (g drho/rho)^2/N^2 (available energy of the density perturbation, N^2 of the initial mean state)'); print('cycle t | mean: PE KE PE+KE drho/rho rms dT/T rms | hydro: same')
for n in (0,1,2,3,5,7,10,12,15,18,20):
    r=[]
    for a in('mean','hydro'): x=load(a,n); o=en(x,N2); r.append(f'{o[0,s].sum():.3e} {o[1,s].sum():.3e} {(o[0,s]+o[1,s]).sum():.3e} {o[2,s].mean():.2e} {o[3,s].mean():.2e}')
    print(x['cycle'],f"{x['time']:.0f}",'|',' | '.join(r))
