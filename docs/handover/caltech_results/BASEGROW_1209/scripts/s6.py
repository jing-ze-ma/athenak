from c6 import *
import sys
CF={'t9':dict(W=[('A1 <0.2%',8.5e5,1.14e6),('A2 <1%',1.14e6,1.43e6),('B 10-50%',1.81e6,2.14e6),('C >50%',2.14e6,2.683e6)],rc=2.35e12,deep=(1.69e12,2.2e12),mid=(2.25e12,2.6e12),cz=(2.65e12,4.2e12),pre=(8.5e5,1.43e6),blk=1.45e5,tt=5.8e4),
't9mlt':dict(W=[('A1 <0.2%',7.5e5,1.1e6),('A2 <1%',1.1e6,1.49e6),('B 10-50%',1.88e6,2.14e6),('C >50%',2.14e6,2.78e6),('D decaying',3.2e6,3.63e6)],rc=2.35e12,deep=(1.69e12,2.2e12),mid=(2.25e12,2.6e12),cz=(2.65e12,3.6e12),pre=(7.5e5,1.49e6),blk=1.85e5,tt=5e4),
'mmO':dict(W=[('A1 <0.01%',1.5e5,3.7e5),('A2 <1%',3.7e5,6.0e5),('B 10-50%',7.5e5,8.25e5),('C >50%',8.25e5,9.2e5),('D after',1.0e6,1.21e6)],rc=8.4e11,deep=(6.75e11,7.7e11),mid=(7.8e11,8.6e11),cz=(8.75e11,9.2e11),pre=(1.5e5,6.0e5),blk=7.5e4,tt=6.2e3),
'mmC':dict(W=[('A1 <0.01%',1.5e5,3.7e5),('A2 <1%',3.7e5,6.0e5),('B 10-50%',7.5e5,8.645e5)],rc=8.4e11,deep=(6.75e11,7.7e11),mid=(7.8e11,8.6e11),cz=(8.75e11,9.2e11),pre=(1.5e5,6.0e5),blk=7.5e4,tt=6.2e3),
'zams':dict(W=[('A1',1.5e5,3.7e5),('A2',3.7e5,6.0e5),('B',7.5e5,8.25e5),('C',8.25e5,9.2e5),('D',1.0e6,1.21e6)],rc=5.2e11,deep=(4.73e11,5.1e11),mid=(5.15e11,5.3e11),cz=(5.36e11,5.47e11),pre=(1.5e5,6.0e5),blk=7.5e4,tt=1e3)}
def scal(D,H,q,h,c):
    r=D['xv']; m=lambda k:D[k][q].mean(0); Fe=m('Fenth'); v=np.sqrt(2*m('ker')/m('rho')); up=r>c['rc']; cz=(r>c['cz'][0])&(r<c['cz'][1]); i=np.flatnonzero(cz)[np.argmax(v[cz])]; ie=np.flatnonzero(cz)[np.argmax(Fe[cz])]
    def cross(y,i0,s): # highest r<r[i0] where y passes below s
        j=i0
        while j>0 and y[j]>s: j-=1
        return r[j]+(r[j+1]-r[j])*(s-y[j])/(y[j+1]-y[j])
    N=np.convolve(m('N2'),np.ones(5)/5,'same'); k=np.flatnonzero(cz&(N<0)); j=k[0] if len(k) else 1; lo=(r>c['rc'])&(r<r[ie]); P=D['ph'][q]; s=P[:,8:].mean(0); kk=np.arange(len(s))+.5
    return {'CZ: v_r rms max [cm/s]':v[i],'CZ: enthalpy flux max / F':Fe[ie],'CZ: KE flux min / F':m('Fke')[cz].min(),'CZ: lower edge N2=0 [cm]':cross(-N,j,0.) if len(k) else np.nan,'CZ: lower edge F_enth=0 [cm]':cross(Fe,ie,0.),'overshoot: r where v_r = 0.1 max [cm]':cross(v,i,.1*v[i]),'overshoot: min F_enth / F':Fe[lo].min() if lo.any() else np.nan,
     'surface: L_top/L_in':np.mean(H['L_top'][h]/H['L_in'][h]),'surface: sd(L_top)/L, detrended':np.std((H['L_top'][h]-np.polyval(np.polyfit(H['t'][h]-H['t'][h][0],H['L_top'][h],1),H['t'][h]-H['t'][h][0]))/H['L_top'][h].mean()),'surface: T_eff [K]':P[:,0].mean(),'surface: R_ph [R_sun]':P[:,2].mean()/6.957e10,'surface: v_r rms at tau=1 [km/s]':P[:,4].mean(),'surface: v_th rms at tau=1 [km/s]':P[:,6].mean(),'surface: v spectrum centroid [cells/wave]':100/((kk*s).sum()/s.sum()),'surface: share of v power < 16 cells':s[6:].sum()/s.sum()}
for tag in sys.argv[1:]:
    c=CF[tag]; D=load(tag); H=hst(tag); t=D['t']; r=D['xv']; out=[]
    def P(*x): l=' '.join(map(str,x)); print(l); out.append(l)
    sel=lambda a,b:((t>=a)&(t<b),(H['t']>=a)&(H['t']<b)); P(f'#### {tag}; turnover Hp/v_r = {c["tt"]:.1e} s'); P('windows: '+'; '.join(f'{n}: {a:.2e}-{b:.2e} s, {sel(a,b)[0].sum()} dumps, {(b-a)/c["tt"]:.0f} turnovers, mean share {D["share"][sel(a,b)[0]].mean():.1e}' for n,a,b in c['W']))
    X=[scal(D,H,*sel(a,b),c) for n,a,b in c['W']]; nb=int(round((c['pre'][1]-c['pre'][0])/c['blk'])); e=np.linspace(*c['pre'],nb+1); Y=[scal(D,H,*sel(a,b),c) for a,b in zip(e[:-1],e[1:])]; tm=.5*(e[1:]+e[:-1])
    P(f'quantity | '+' | '.join(n for n,_,_ in c['W'])+f' | natural: sd of {nb} block means ({c["blk"]:.1e} s) before the wave, trend/block-length there')
    for k in X[0]:
        y=np.array([z[k] for z in Y]); g=np.polyfit(tm-tm.mean(),y,1); rs=np.std(y-np.polyval(g,tm-tm.mean()),ddof=2) if nb>3 else np.std(y,ddof=1); base=np.mean([X[1][k],X[0][k]]); P(f'{k} | '+' | '.join(f'{x[k]:.5g}' for x in X)+f' | sd {np.std(y,ddof=1):.2g} (detrended {rs:.2g}) trend {g[0]*c["blk"]:+.2g} || (last windows - A)/sd: '+' '.join(f'{(x[k]-base)/np.std(y,ddof=1):+.1f}' for x in X[2:]))
    P('profiles: largest |change| in each layer, window minus A2, against A2 minus A1 (natural) [d ln rho, d ln T, d s/(4 pr/p+..)= ds, frac. radiative flux]')
    def pf(a,b): q=sel(a,b)[0]; return {k:D[k][q].mean(0) for k in('rho','T','s','Frad','Fenth','Fke','ker','Fmean')}
    W=[pf(a,b) for _,a,b in c['W']]; ls=c['deep'],c['mid'],c['cz']; nm=('deep','between','conv. zone')
    for (a,b),n in zip(ls,nm):
        q=(r>=a)&(r<=b); f=lambda x,y:(np.abs(np.log(x['rho']/y['rho'])[q]).max(),np.abs(np.log(x['T']/y['T'])[q]).max(),np.abs(x['s']-y['s'])[q].max(),np.abs(x['Frad']-y['Frad'])[q].max(),np.abs(x['Fenth']-y['Fenth'])[q].max(),np.abs(x['Fke']-y['Fke'])[q].max()); P(f'  {n} {a:.2e}-{b:.2e}: natural A2-A1 '+' '.join(f'{x:.1e}' for x in f(W[1],W[0]))+' | '+' | '.join(f'{c["W"][i][0]}-A2 '+' '.join(f'{x:.1e}' for x in f(W[i],W[1])) for i in range(2,len(W))))
    # shift of a mass shell just above the wave
    M=lambda x:np.r_[0,np.cumsum(x['rho']*D['V'])]; ra=c['mid'][0]; ma=np.interp(ra,D['xf'],M(W[1])); P('  radius of the mass shell that sits at %.2e in A2, change/r: '%ra+' '.join(f'{c["W"][i][0]} {np.interp(ma,M(W[i]),D["xf"])/ra-1:+.1e}' for i in range(len(W))))
    i=D['Val'].shape[1]-1; P('  aligned 5-16 cell v_r at %.2e (top of the analysed layer) / total v_r there, per window: '%r[i]+' '.join(f'{np.sqrt(D["Val"][sel(a,b)[0],i].mean()):.1e}/{np.sqrt(D["vr2"][sel(a,b)[0],i].mean()):.1e}' for _,a,b in c['W']))
    open(B+f'out/effect_{tag}.txt','w').write('\n'.join(out)+'\n'); np.savez(B+f'prof_{tag}.npz',r=r,names=[n for n,_,_ in c['W']],**{f'{k}_{i}':W[i][k] for i in range(len(W)) for k in W[i]},share=D['share'],t=t)
