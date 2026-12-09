from c6 import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False}); c1,c2='#2a78d6','#d9730d'
def shr(tag): D=load(tag); t=D['t']/86400; s=D['share']*100; return t,np.where((t<8.5)&(tag[:2]=='t9'),np.nan,s)
S={k:shr(k) for k in('mmO','mmC','t9','t9mlt')}
def fig(cur,title,win,out,xl):
    f,ax=plt.subplots(figsize=(7,4.3))
    for x,y in win: ax.axvspan(*x,color='0.88',lw=0); ax.text(np.mean(x),190,y,ha='center',va='top',fontsize=7.5,color='0.3')
    for k,l,c in cur: t,s=S[k]; ax.semilogy(t,np.where(s>0,s,np.nan),color=c,lw=1.8,label=l)
    for y in(1,10,50): ax.axhline(y,color='0.6',lw=.7,ls=':'); ax.text(xl[1],y,f' {y} %',va='center',fontsize=9,color='0.35')
    ax.set(xlim=xl,ylim=(1e-3,200),xlabel='Time since the start of the simulation [days]',ylabel='Flux carried by the grid wave\n[% of the stellar flux]',title=title); ax.legend(frameon=False,loc='lower right',fontsize=9.5); plt.tight_layout(); plt.savefig(B+'out/'+out,dpi=300); plt.close()
fig([('mmO','old code version',c1),('mmC','new code version',c2)],'35 solar-mass main-sequence star: deep radiative layer',[((5,10),'window of the\nHR-diagram table')],'fig_wave_flux_m35mms.png',(0,14))
fig([('t9','without mixing-length flux',c1),('t9mlt','with mixing-length flux',c2)],'56 solar-mass luminous blue variable: deep radiative layer',[((17.25,22.25),'HR-diagram table\n(mixing-length run)')],'fig_wave_flux_t9l62.png',(0,42))
for tag,ttl,u,xl,vl in(('mmO','35 solar-mass main-sequence star (old code version)',1e11,(6.75,9.6),(1e3,2e7)),('t9','56 solar-mass luminous blue variable, without mixing-length flux',1e12,(1.69,5.5),(1e4,3e7)),('t9mlt','56 solar-mass luminous blue variable, with mixing-length flux',1e12,(1.69,4.2),(1e4,3e7))):
    z=np.load(B+f'prof_{tag}.npz'); r=z['r']/u; n=len(z['names']); q=(r>=xl[0])&(r<=xl[1]); lab=['before, first half','before, second half','wave 10-50 % of the flux','wave > 50 %','wave decayed' if tag=='mmO' else 'wave decaying']; col=['0.7','k','#e0a030','#c8322b','#2a78d6']; f,ax=plt.subplots(1,3,figsize=(14,4))
    for i in range(n): ax[0].plot(r[q],z[f'Fenth_{i}'][q],color=col[i],lw=1.5,label=lab[i]); ax[1].semilogy(r[q],np.sqrt(2*z[f'ker_{i}']/z[f'rho_{i}'])[q],color=col[i],lw=1.5)
    for i in [0]+list(range(2,n)): ax[2].plot(r[q],100*np.log(z[f'T_{i}']/z['T_1'])[q],color=col[i],lw=1.5)
    ax[0].set(ylabel='Enthalpy flux / stellar flux'); ax[1].set(ylabel='Radial velocity, rms [cm/s]',ylim=vl); ax[2].set(ylabel='Temperature change from\n"before, second half" [%]',ylim=(-1.5,1.5) if tag=='mmO' else (-8,8)); ax[0].legend(frameon=False,fontsize=8.5)
    for a in ax: a.set_xlabel(f'Radius [1e{int(np.log10(u))} cm]')
    f.suptitle(ttl,fontsize=12); plt.tight_layout(); plt.savefig(B+f'out/fig_profiles_{tag}.png',dpi=110); plt.close()
