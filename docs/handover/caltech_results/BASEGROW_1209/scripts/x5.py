import numpy as np,glob
def ld(tag): return [np.load(f) for f in sorted(glob.glob(f'red5/{tag}_[0-9]*.npz'))]
print('W2/W1E: aligned growth per 0.01 cycles/cell bin (r 6.8-7.4e11): cells: v_r at 2.0e5, at end, rate 2.0e5-end, axis share end')
for tag in('mm_W1','mm_W1E','mm_W2'):
    Z=ld(tag); T=np.array([float(z['t']) for z in Z]); r=Z[0]['xv'][Z[0]['I']]; q=(r>6.8e11)&(r<7.4e11); A=np.array([np.median(z['S'][q][:,:,[0,5]].sum(2),0) for z in Z])**.5; S=np.array([np.median(z['S'][q].sum(2),0) for z in Z])
    for w in ((1.9e5,2.68e5),):
        u=(T>w[0])&(T<=w[1]); i,j=np.where(u)[0][[0,-1]]
        print(tag,' '.join(f'{100/(b+.5):.1f}c:{A[i,b]:.0e}>{A[j,b]:.0e} {np.polyfit(T[u],np.log(A[u,b]),1)[0]*1e5:+.1f}e-5 a{A[j,b]**2/S[j,b]:.2f}' for b in range(2,17)))
print('bsg below 1.9e12, aligned 8-16 and 16-33 stored cells: v_r max, axis share; late growth')
for tag in('bsg_c1','bsg_F','bsg_rc3','bsg_ia11','bsg_fresh','bsg_li1104','bsg_li1014','bsg_1012'):
    Z=ld(tag); T=np.array([float(z['t']) for z in Z]); r=Z[0]['xv'][Z[0]['I']]; q=(r<1.9e12); l=[]
    for a,b in((6,12),(3,6)):
        al=np.array([z['S'][q][:,a:b][:,:,[0,5]].sum((1,2)).max() for z in Z])**.5; sh=np.array([z['S'][q][:,a:b][:,:,[0,5]].sum()/max(z['S'][q][:,a:b].sum(),1e-99) for z in Z]); u=T>2e6; l.append(f'end v {al[-1]:.1e} max(t>2e6) {al[u].max():.1e} share {np.median(sh[u]):.2f} rate {np.polyfit(T[u],np.log(al[u]),1)[0]:+.1e}')
    z=Z[-1]; F=z['par'][6]*(z['xf'][0]/r[q])**2; Q=z['Q'][q].sum(2)/F[:,None]; i=abs(Q.sum(1)).argmax(); print(tag,f'{T[-1]:.2e}',' || '.join(l),f'|| total flux/F {Q.sum(1)[i]:+.2e} at {r[q][i]:.2e}, by cells >100:{Q[i,0]:+.1e} 50-100:{Q[i,1]:+.1e} 33-50:{Q[i,2]:+.1e} <33:{Q[i,3:].sum():+.1e}')
print('angle distribution (15 deg bins from theta axis) of the 17-50 cell band')
for tag,r0 in(('t9_c4',1.75e12),('t9mlt_F',1.78e12),('mm_W05',7.1e11),('mm_W1',7.1e11)):
    Z=ld(tag)
    for z in (Z[len(Z)//2],Z[-1]):
        i=abs(z['xv'][z['I']]-r0).argmin(); s=z['S'][i][2:6].sum(0); F=z['par'][6]*(z['xf'][0]/r0)**2; qa=z['Q'][i][2:6].sum()/F; print(tag,f"{float(z['t']):.2e}",'v',f'{s.sum()**.5:.1e}',np.round(s/s.sum(),2),'flux/F of this band',f'{qa:+.2e}')
print('t9: time when aligned 5-16 cell flux share (max over r<2.2e12) passes 1,5,10,50 %')
for tag in('t9_c4','t9mlt','t9_fresh','t9_t9r'):
    Z=ld(tag);T=np.array([float(z['t']) for z in Z]); r=Z[0]['xv'][Z[0]['I']]; q=r<2.2e12; F=Z[0]['par'][6]*(Z[0]['xf'][0]/r[q])**2; f=np.array([(z['Q'][q][:,6:20][:,:,[0,5]].sum((1,2))/F).max() for z in Z]); print(tag,'max',f'{f.max():.2f} at {T[f.argmax()]:.2e}',[f'{x:.0%}: {T[np.where(f>x)[0][0]]:.2e}' if (f>x).any() else f'{x:.0%}: -' for x in(.01,.05,.1,.5)],'end',f'{f[-1]:.3f}')
