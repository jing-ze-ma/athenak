import numpy as np,glob
from a5fn import N2
def ld(tag): return [np.load(f) for f in sorted(glob.glob(f'red5/{tag}_[0-9]*.npz'))]
print('bsg_li1104 r=1.53e12, 33-100 cell band: t, v, angle bins, flux/F, N2')
for z in ld('bsg_li1104')[10::4]:
    i=abs(z['xv'][z['I']]-1.53e12).argmin(); s=z['S'][i][1:3].sum(0); F=z['par'][6]*(z['xf'][0]/1.53e12)**2; print(f"{float(z['t']):.2e} {s.sum()**.5:.1e}",np.round(s/s.sum(),2),f"{z['Q'][i][1:3].sum()/F:+.1e} N2 {N2(z)[0][z['I'][i]]:+.1e}")
print('stable layers above the base in the last dumps: contiguous N2>0 ranges (thick part, T>3e4 K), axis share of the 5-16 cell band (median, max), v band')
for tag in('zams_c1','zams_lumr','t9_c4','t9mlt','t9mlt_F','bsg_c1','bsg_F'):
    z=ld(tag)[-1]; n2,T=N2(z); I=z['I']; n2=n2[I];T=T[I];r=z['xv'][I]; s=(n2>0)&(T>3e4); e=np.flatnonzero(np.diff(np.r_[0,s.astype(int),0])); L=[]
    for a,b in zip(e[::2],e[1::2]):
        if b-a<4: continue
        S=z['S'][a:b][:,6:20]; sh=S[:,:,[0,5]].sum((1,2))/S.sum((1,2)); L.append(f'{r[a]:.2e}-{r[b-1]:.2e}: share med {np.median(sh):.2f} max {sh.max():.2f} @{r[a+sh.argmax()]:.2e} v {S.sum((1,2)).max()**.5:.1e}')
    print(tag,f"{float(z['t']):.2e}",' | '.join(L))
