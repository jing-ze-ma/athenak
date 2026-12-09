# energy budget of the measured mode: KE + available PE; which term feeds it
import numpy as np,pickle,sys
sys.path.insert(0,'/resnick/scratch/jingze/basegrow_1209'); import lin
from n2 import prof
W=sys.argv[1]; D=pickle.load(open(f'/resnick/scratch/jingze/basegrow_1209/dmd_{W}.pkl','rb')); kb=int(sys.argv[2]); tag=sys.argv[3]
Z=np.load(f'/resnick/scratch/jingze/basegrow_1209/red2/{tag}/{kb:05d}.npz'); pr=prof(Z); r=pr['r'][:140]; g=4.6449357021e27/r**2; KU=7.4749268633e-09; V=(np.diff(Z['xf']**3)/3)[:140]
rho,p,E=[Z[q][:140] for q in('rho','p','E')]; T=p/rho; P=p+E/3; ddr=lambda f:np.gradient(f,r); dv=lambda f:ddr(r*r*f)/r**2
kap,kT,kR=lin.opac(T*KU,rho,'bilinear'); Dc=2.99792458e10/(3*kap*rho); F0=-Dc*ddr(E); G1,b=[pr[q][:140] for q in('G1','b')]; G3m1=(G1-b)/(4-3*b); N2=pr['N2'][:140]; c2=G1*P/rho
out=[]
for m in list(D)[:int(sys.argv[4])]:
    sg,am=D[m]
    for n in (0,1):
        s=sg[n]
        if abs(s.imag)<1e-4: continue
        f=dict(zip(['vr','vt','vp','rho','p','E','F'],am[n].reshape(7,140)))
        kt,kp=[q*2*np.pi/(0.3490658504*r) for q in m]; kh=np.hypot(kt,kp); vh=(kt*f['vt']+kp*f['vp'])/kh; vs=(kp*f['vt']-kt*f['vp'])/kh; vr=f['vr']; Pp=f['p']+f['E']/3; Tp=f['p']/p-f['rho']/rho
        Fd=-Dc*ddr(f['E'])+F0*(-(1+kR)*f['rho']/rho-kT*Tp); dF=dv(Fd)+kh**2*Dc*f['E']
        # theta = P'/c2 - rho' (entropy-like density deficit): sig*theta = rho N2/g vr - (G3-1) dF/c2 + R_s
        th=Pp/c2-f['rho']; Qd=-G3m1*dF/c2; Rs=s*th+rho*N2/g*vr*(-1)*(-1) if 0 else s*th-(-1)*0-0
        adv=-rho*N2/g*vr     # P'/c2-rho' decreases with upward motion in a stable layer
        Rs=s*th-adv-Qd
        Rh=s*rho*vh+1j*kh*Pp; Rr=s*rho*vr+ddr(Pp)+g*f['rho']
        A=g**2/(rho*N2)  # PE density = A|th|^2/2
        I=lambda x:(x*V)[1:100].sum(); KE=I(.5*rho*(abs(vr)**2+abs(vh)**2)); PE=I(.5*A*abs(th)**2); tot=2*(KE+PE)
        w=dict(Rr=I((Rr*vr.conj()).real),Rh=I((Rh*vh.conj()).real),diff=I((A*Qd*th.conj()).real),Rs=I((A*Rs*th.conj()).real))
        # exact remainder: -v*.gradP' and compressibility
        flux=I((-(ddr(Pp)*vr.conj())-1j*kh*Pp*vh.conj()).real)+I((g*(th-(-f['rho'])-0*th)*0).real) ; cpr=I(((-g*f['rho']-g*th)*vr.conj()).real)
        L=f'mode {m} sig {s.real:+.2e} {s.imag:+.2e}: KE/PE {KE/PE:.2f}; contributions to amplitude growth [1/s]: rad. diffusion {w["diff"]/tot:+.2e}, entropy residual {w["Rs"]/tot:+.2e}, horiz. momentum residual {w["Rh"]/tot:+.2e}, radial momentum residual {w["Rr"]/tot:+.2e}, pressure work {flux/tot:+.2e}, compress. {cpr/tot:+.2e}; sum {(sum(w.values())+flux+cpr)/tot:+.2e}; |vsol|/|vh| {np.sqrt(I(abs(vs)**2)/I(abs(vh)**2)):.2f}'
        print(L); out.append(L)
    if m==list(D)[0] or m==list(D)[2]:
        s=sg[0];  f=dict(zip(['vr','vt','vp','rho','p','E','F'],am[0].reshape(7,140)))
        n=0
        print('   i   Rs/adv (complex)    diff/adv      theta/adv*s    Rh/(rho vh) [1/s]   | density of Rs work, diff work')
        # recompute for mode 0
        kt,kp=[q*2*np.pi/(0.3490658504*r) for q in m]; kh=np.hypot(kt,kp); vh=(kt*f['vt']+kp*f['vp'])/kh; vr=f['vr']; Pp=f['p']+f['E']/3; Tp=f['p']/p-f['rho']/rho
        Fd=-Dc*ddr(f['E'])+F0*(-(1+kR)*f['rho']/rho-kT*Tp); dF=dv(Fd)+kh**2*Dc*f['E']; th=Pp/c2-f['rho']; Qd=-G3m1*dF/c2; adv=-rho*N2/g*vr; Rs=s*th-adv-Qd; Rh=s*rho*vh+1j*kh*Pp
        for i in(3,6,10,15,20,28,36,44,52,60,70,80): print(f'  {i:3d} {Rs[i]/adv[i]:+.3f} {Qd[i]/adv[i]:+.3f} {s*th[i]/adv[i]:+.3f} {Rh[i]/rho[i]/vh[i]:+.2e} Rs/th {Rs[i]/th[i]:+.2e} Qd/th {Qd[i]/th[i]:+.2e}')
