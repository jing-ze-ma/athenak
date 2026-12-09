from c6 import *
import sys
for tag,edges in (('t9',np.arange(0,2.8e6,1.5e5)),('mmO',np.arange(0,1.25e6,6e4)),('mmC',np.arange(0,9e5,6e4)),('zams',np.arange(0,1.25e6,1.2e5))):
    if len(sys.argv)>1 and tag not in sys.argv[1:]: continue
    D=load(tag); H=hst(tag); t=D['t']; r=D['xv']; n=len(t)
    ph=np.median(D['ph'][:,2]); th=r<ph*.97
    print('##',tag,n,'R_ph',f'{ph:.3e}'); print('tbin share rshare | CZ: N2<0 range (mean state) , vrms max @r, Hp, turnover Hp/v | Fenth max @, Fenth<0 min @ | r(v=0.1 vmax) | L_top/L_in mean sd | Teff Rph/Rsun vph_rms | heat content above wave r [erg/(L s)]')
    for a,b in zip(edges[:-1],edges[1:]):
        q=(t>=a)&(t<b); h=(H['t']>=a)&(H['t']<b)
        if q.sum()<2: continue
        N2=D['N2'][q].mean(0); N=np.convolve(N2,np.ones(5)/5,'same'); u=np.flatnonzero((N<0)&th); v=np.sqrt(D['ker'][q].mean(0)*2/D['rho'][q].mean(0)); Fe=D['Fenth'][q].mean(0); i=np.argmax(np.where(th,Fe,-9)); lo=(r<r[i])&(r>r[0]*1.03); j=np.argmin(np.where(lo,Fe,9)); z0=np.flatnonzero((Fe[:i]<=0))[-1] if (Fe[:i]<=0).any() else 0
        vm=v[i]; ov=np.flatnonzero(v[:i]<.1*vm); dm=(D['u'][q].mean(0)*D['V']); L=D['par'][6]*D['xf'][0]**2; iw=np.searchsorted(r,np.median(D['rshare'][q])); P=D['ph'][q].mean(0)
        print(f"{(a+b)/2:.2e} {D['share'][q].mean():+.1e} {np.median(D['rshare'][q]):.3e} | {r[u[0]] if len(u) else 0:.3e}-{r[u[-1]] if len(u) else 0:.3e} | v {vm:.2e} @{r[i]:.2e} Hp {D['Hp'][q].mean(0)[i]:.1e} tt {D['Hp'][q].mean(0)[i]/vm:.1e} | {Fe[i]:+.3f}; {Fe[j]:+.4f} @{r[j]:.3e} zero {r[z0]:.3e} | {r[ov[-1]] if len(ov) else 0:.3e} | {np.mean(H['L_top'][h]/H['L_in'][h]):.4f} {np.std(H['L_top'][h]/H['L_in'][h]):.4f} | {P[0]:.0f} {P[2]/6.957e10:.3f} {P[4]:.1f} | {dm[iw:].sum()/L:.2e} {dm[z0:].sum()/L:.2e}")
