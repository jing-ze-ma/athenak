# regress the entropy-equation residual of the measured modes on (i k_h v_h) [velocity slip gas/radiation] and p_gas' [HLLC pressure-jump mass flux]
import numpy as np,pickle,sys
sys.path.insert(0,'/resnick/scratch/jingze/basegrow_1209'); import lin
from lin2 import vl
from n2 import prof
KU=7.4749268633e-09
for W,kb,tag in (('C_440000',284,'C0'),('C_560000',352,'C')):
    D=pickle.load(open(f'/resnick/scratch/jingze/basegrow_1209/dmd_{W}.pkl','rb'))
    Z=np.load(f'/resnick/scratch/jingze/basegrow_1209/red2/{tag}/{kb:05d}.npz'); pr=prof(Z); r=pr['r'][:140]; g=4.6449357021e27/r**2
    rho,p,E=[Z[q][:140] for q in('rho','p','E')]; T=p/rho; P=p+E/3; ddr=lambda f:np.gradient(f,r); dv=lambda f:ddr(r*r*f)/r**2
    kap,kT,kR=lin.opac(T*KU,rho,'bilinear'); Dc=2.99792458e10/(3*kap*rho); F0=-Dc*ddr(E); G1,b=[pr[q][:140] for q in('G1','b')]; G3m1=(G1-b)/(4-3*b); N2=pr['N2'][:140]; c2=G1*P/rho; cg=np.sqrt(5/3*p/rho)
    for m,(sg,am) in D.items():
        n=0; s=sg[n]
        if abs(s.imag)<1e-4: continue
        f=dict(zip(['vr','vt','vp','rho','p','E','F'],am[n].reshape(7,140))); kt,kp=[q*2*np.pi/(0.3490658504*r) for q in m]; kh=np.hypot(kt,kp); vh=(kt*f['vt']+kp*f['vp'])/kh; vr=f['vr']; Pp=f['p']+f['E']/3; Tp=f['p']/p-f['rho']/rho
        Fd=-Dc*ddr(f['E'])+F0*(-(1+kR)*f['rho']/rho-kT*Tp); dF=dv(Fd)+kh**2*Dc*f['E']; th=Pp/c2-f['rho']; Rs=s*th+rho*N2/g*vr+G3m1*dF/c2
        H=G3m1*4*E/3/c2                       # d theta/dt = -H * div(a_E - a_gas)
        X1=-H*1j*kh*vh; nl=256; t=2*np.pi*np.hypot(*m)/nl; dx=r*0.3490658504/nl; X2=H*f['p']/(rho*cg*dx)  # gas leaves where p'>0: a_gas div = +Dj p'/(rho c), theta += H Dj dx ...
        I=slice(5,70); w=1/np.sqrt(rho[I]); A=np.c_[X1[I]*w,X2[I]*w]; c,_,_,_=np.linalg.lstsq(A,Rs[I]*w,rcond=None); res=np.linalg.norm(A@c-Rs[I]*w)/np.linalg.norm(Rs[I]*w)
        a1=np.vdot(A[:,0],Rs[I]*w)/np.vdot(A[:,0],A[:,0]); r1=np.linalg.norm(a1*A[:,0]-Rs[I]*w)/np.linalg.norm(Rs[I]*w)
        Rh=s*vh+1j*kh*Pp/rho; nu=-np.vdot(vh[I],Rh[I])/np.vdot(vh[I],vh[I]); S,C=np.sin(t/2),np.cos(t/2); l=vl(t); Dj=lambda l:2*S*S*(1-l*C*C)
        print(W,m,f'slip (a_rad-a_gas)/v_h measured {c[0]:+.3f} ; p-jump coef {c[1]:+.4f}; misfit {res:.2f} | slip only {a1:+.3f} misfit {r1:.2f} | theory: slip {C-(C+l*np.sin(t)*S/2):+.3f} (van Leer), p-jump {Dj(l):+.4f}; drag measured {nu.real:.2e}{nu.imag:+.1e}j theory {Dj(l)*np.interp(7.09e11,r,cg/dx):.2e}')
