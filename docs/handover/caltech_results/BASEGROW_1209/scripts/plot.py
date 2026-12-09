import numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
B='/resnick/scratch/jingze/basegrow_1209/'; plt.rcParams.update({'font.size':9,'axes.grid':True,'grid.alpha':.25})
h=np.load(B+'hst.npz'); b=np.load(B+'band.npz'); c1,c2,c3,c4='#2a78d6','#e07b00','#3a9a5b','#8a4fbf'
f,ax=plt.subplots(1,2,figsize=(11,4))
for k,n,c in(('m35mms__C3_Ctrunk','C3, then C trunk',c1),('m35mms__c1_lumr','old trunk (c1, lumr)',c2)): a=h[k]; ax[0].semilogy(a[:,0]/1e5,np.maximum(a[:,7],1e37),color=c,lw=1.2,label=n)
ax[0].set(xlabel='t [1e5 s]',ylabel='radial KE, whole wedge [erg]',ylim=(1e38,2e40),title='history file'); ax[0].legend()
for a,n,c in((b['a'],'C3, then C trunk',c1),(b['b'],'old trunk',c2)): ax[1].semilogy(a[1:,0]/1e5,a[1:,1],'o-',ms=2.5,lw=1,color=c,label=n+', 20-27 waves')
a=b['a']; ax[1].semilogy(a[1:,0]/1e5,a[1:,2],color='0.5',lw=1,label='C, 1-4 waves'); ax[1].axvline(3.399,color='0.3',ls=':'); ax[1].axvline(5.185,color='0.3',ls='--'); ax[1].text(3.42,1e24,'binary swap',fontsize=7); ax[1].text(5.2,1e24,'restart',fontsize=7)
ax[1].set(xlabel='t [1e5 s]',ylabel='radial KE at r < 7.87e11 cm [erg]',title='by lateral wave number (waves per 0.349 rad)'); ax[1].legend(fontsize=7); plt.tight_layout(); plt.savefig(B+'out/growth.png',dpi=90)
f,ax=plt.subplots(1,2,figsize=(11,4)); s=np.load(B+'scan.npz')
for n,nl,c in(('W05',128,c3),('W1',256,c1),('W2',512,c2)):
    z=np.load(B+f'res_{n}.npz'); t=z['t'];S=z['S'].sum(1); i=abs(t-2.5e5).argmin(); k=np.arange(130); q=(S[i]>0)&(k%2==0); ax[0].semilogy(k[q],S[i][q],'o-',ms=3,color=c,label=f'{nl} cells per 0.349 rad, HLLC')
z=np.load(B+'res_W1E.npz'); i=abs(z['t']-2.5e5).argmin(); S=z['S'].sum(1)[i]; q=(S>0)&(np.arange(130)%2==0); ax[0].semilogy(np.arange(130)[q],S[q],'s--',ms=3,color=c4,label='256 cells, HLLE')
ax[0].set(xlim=(0,64),ylim=(1e24,1e37),xlabel='waves per 0.349 rad',ylabel='radial KE at r < 7.87e11 cm [erg]',title='half-wedge runs hllres_1127 at t = 2.5e5 s'); ax[0].legend(fontsize=7)
for nl,n,c in((128,'W05',c3),(256,'W1R2',c1),(512,'W2',c2)):
    g=s[f'{nl}_1.0'] if f'{nl}_1.0' in s else None; v=s[f'{nl}_vl']; ax[1].plot(v[:,0],v[:,1]*1e5,color=c,label=f'linear theory with the scheme, {nl} cells')
    z=np.load(B+f'res_{n}.npz'); t=z['t'];S=z['S'].sum(1); q=(t>1.1e5)&(t<1.9e5); ks=np.arange(10,47,2); ax[1].plot(ks,[np.polyfit(t[q],np.log(S[q,k]),1)[0]/2*1e5 for k in ks],'o',ms=4,color=c,label=f'measured {n}, t = 1.1-1.9e5 s')
ax[1].axhline(0,color='k',lw=.7); ax[1].set(ylim=(-4,8),xlim=(4,48),xlabel='waves per 0.349 rad',ylabel='amplitude growth rate [1e-5 / s]',title='theory against measurement'); ax[1].legend(fontsize=6.5); plt.tight_layout(); plt.savefig(B+'out/resolution_theory.png',dpi=90)
