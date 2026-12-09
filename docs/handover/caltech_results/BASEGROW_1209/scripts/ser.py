from c6 import *
from s6fn import scal,CF
out=[]
for tag,w in(('t9',1.45e5),('t9mlt',1.8e5),('mmO',7.5e4)):
    D=load(tag);H=hst(tag);c=CF[tag];t=D['t']; K=['CZ: v_r rms max [cm/s]','CZ: enthalpy flux max / F','CZ: lower edge F_enth=0 [cm]','overshoot: r where v_r = 0.1 max [cm]','surface: L_top/L_in','surface: sd(L_top)/L, detrended','surface: T_eff [K]','surface: R_ph [R_sun]','surface: v_r rms at tau=1 [km/s]']; out.append(f'## {tag}: t share | '+' | '.join(K))
    for a in np.arange(c['pre'][0],t[-1]-.6*w,w): q=(t>=a)&(t<a+w); h=(H['t']>=a)&(H['t']<a+w); x=scal(D,H,q,h,c); out.append(f'{a+w/2:.3e} {D["share"][q].mean():.1e} | '+' | '.join(f'{x[k]:.4g}' for k in K))
print('\n'.join(out)); open('out/effect_time_series.txt','w').write('\n'.join(out)+'\n')
