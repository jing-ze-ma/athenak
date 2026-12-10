# 09dl item 4: share of the radial radiation force at tau 0.1-30 in cells with chi dr > 1 whose OUTER radial neighbour has chi dr < 0.1
exec(open('/resnick/scratch/jingze/dev_1209/phot.py').read().split("for nm,P,ns in")[0])
for n in (312,336,384,432,456,480):
    x=vett.read_bin(f'{C}.vet.{n:05d}.bin'); g=vett.read_bin(f'{C}.hydro_w.{n:05d}.bin'); r,rf=x['_x1v'],x['_x1f']; dr=np.diff(rf); n2=g['dens'].shape[1]; th=np.linspace(1.39626340159546358,1.74532925199432953,n2+1); w=(np.cos(th[:-1])-np.cos(th[1:]))[None,:,None]
    tau,chi=tau1(g,r,dr); F=x['vet_f1']-4/3*x['vet_e'].astype(float)*g['velx']; vol=w*np.diff(rf**3)/3; s=(tau>.1)&(tau<30); cd=chi*dr; o=np.ones_like(cd); o[...,:-1]=cd[...,1:]; b=s&(cd>1)&(o<.1); out=[]
    for nm,q in(('cell F',F),('phi1',x['vet_phi1'].astype(float))): f=chi*q*vol; out.append(f'{nm}: {f[b].sum()/f[s].sum():.4f} (|.| {np.abs(f[b]).sum()/np.abs(f[s]).sum():.4f})')
    b2=s&(cd>1)&(o<.3); f=chi*F*vol; print(n,f"t {x['time']:.4g} cells in tau range {s.sum()}, such cells {b.sum()} ({b.sum()/s.sum():.2e}) share of force",' | '.join(out),f'| with outer < 0.3: {f[b2].sum()/f[s].sum():.4f}')
