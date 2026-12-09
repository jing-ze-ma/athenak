import numpy as np,sys
GM=4.6449357021e27; AR=2.3619941258e-47; KU=7.4749268633e-09
def prof(R):
    r=R['xv']; p=R['p']; pr=R['E']/3; P=p+pr; rho=R['rho']; T=p/rho; b=p/P
    G1=b+(4-3*b)**2*(2/3)/(b+12*(2/3)*(1-b)); G3m1=(G1-b)/(4-3*b)
    nad=G3m1/G1; dl=(4-3*b)/b
    d=lambda q:np.gradient(np.log(q),r)
    g=GM/r**2; geff=-np.gradient(P,r)/rho
    nab=d(T)/d(P); Hp=-1/d(P)
    N2=geff*(d(P)/G1-d(rho)); N2b=geff*dl/Hp*(nad-nab)
    s=np.log(T**1.5/rho)+4*pr/p   # entropy per k/mu mH
    return dict(r=r,P=P,rho=rho,T=T,b=b,G1=G1,nad=nad,nab=nab,Hp=Hp,N2=N2,N2b=N2b,s=s,g=g,geff=geff,cs=np.sqrt(G1*P/rho),dl=dl)
if __name__=='__main__':
    B='/resnick/scratch/jingze/basegrow_1209/red/'
    for tag,k in (('C0',0),('C0',96),('C0',240),('C',336),('C',400),('C',480),('O',480),('O',560),('O',664)):
        try: R=np.load(f'{B}{tag}/{k:05d}.npz')
        except Exception as e: print(tag,k,e); continue
        q=prof(R); print(tag,k,'t',float(R['t']))
        print('   r[e11]   T[MK]     rho      beta   nab-nad    N2        N2b     Hp[e10]  g/geff  F/F0      Fconv/F0    vr_rms   vh_rms   s')
        for i in list(range(0,12,2))+list(range(12,60,8))+list(range(60,220,14)):
            F0=1.8587122274e14*(6.74635e11/q['r'][i])**2; Fc=R['Fh'][i]-R['mr'][i]/R['rho'][i]*R['h'][i]
            print(f"{i:3d} {q['r'][i]/1e11:.4f} {q['T'][i]*KU/1e6:.4f} {q['rho'][i]:.3e} {q['b'][i]:.3f} {q['nab'][i]-q['nad'][i]:+.2e} {q['N2'][i]:+.2e} {q['N2b'][i]:+.2e} {q['Hp'][i]/1e10:.3f} {q['g'][i]/q['geff'][i]:.4f} {R['F'][i]/F0:.5f} {Fc/F0:+.2e} {R['vr2'][i]**.5:.2e} {(R['vt2'][i]+R['vp2'][i])**.5:.2e} {q['s'][i]:.5f}")
