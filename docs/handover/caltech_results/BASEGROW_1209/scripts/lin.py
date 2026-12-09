# linear non-adiabatic eigenmodes of the IC envelope: gas+rad LTE, equilibrium diffusion, run's kappa table, closed wall, fixed flux below
import numpy as np,sys
from scipy.linalg import eig
from scipy.interpolate import CubicSpline,RectBivariateSpline,RegularGridInterpolator as RGI
Q='/resnick/groups/carnegie_poc/jingze/fresh_prod_1120/'
GM=4.6449357021e27; a=7.5657332e-15; c=2.99792458e10; kb=1.380649e-16; mu=.6215*1.66053906660e-24; Rg=kb/mu
A=open(Q+'tables/rosseland_mesakap_gs98_x0.70_z0.02.txt').read().splitlines(); v=np.array([float(x) for x in A if x.strip() and x[0]!='#'][:217*421]).reshape(217,421)
lT=2.6+.025*np.arange(217); lD=-21+.05*np.arange(421); tab=RGI((lT,lD),v); spl=RectBivariateSpline(lT,lD,v,s=0)
ic=np.loadtxt(Q+'m35mms/ic_m35mms.txt',comments='#')
def opac(T,rho,mode):
    x,y=np.log10(T),np.log10(rho)
    if mode=='spline': return 10**spl.ev(x,y),spl.ev(x,y,dx=1),spl.ev(x,y,dy=1)
    k=tab(np.c_[x,y]); h=1e-5; return 10**k,(tab(np.c_[x+h,y])-tab(np.c_[x-h,y]))/(2*h),(tab(np.c_[x,y+h])-tab(np.c_[x,y-h]))/(2*h)
def modes(kn,r1=8.3e11,n=320,r0=6.74635e11,kmode='bilinear',kT=1.,kR=1.,diff=1.,adiab=False,topT=True,vec=False,sg=None):
    rf=np.linspace(r0,r1,n+1); rc=.5*(rf[1:]+rf[:-1]); dr=rf[1]-rf[0]
    f=lambda j,x:np.exp(CubicSpline(np.log(ic[::4,0]),np.log(ic[::4,j]))(np.log(x)))
    def st(x):
        rho=f(1,x);T=f(5,x); p=rho*Rg*T; pr=a*T**4/3; P=p+pr; b=p/P; G1=b+(4-3*b)**2*(2/3)/(b+8*(1-b)); G3=1+(G1-b)/(4-3*b); k,kt,kr=opac(T,rho,kmode)
        return rho,T,p,pr,P,b,G1,G3,k,kt*kT,kr*kR
    rho,T,p,pr,P,b,G1,G3,k,kt,kr=st(rc); Rf,Tf,_,prf,_,_,G1f,_,kf,ktf,krf=st(rf)
    # background gradients from the equations themselves (HSE + radiative equilibrium)
    L=ic[0,3]*ic[0,0]**2; F0=L/rf**2; gf=GM/rf**2; g=GM/rc**2
    kh=lambda x:kn*2*np.pi/(0.3490658504*x)
    # unknowns at centres: u=ln rho' (rho'/rho), w=T'/T, h=i*vh ; at interior faces 1..n-1: vr
    N=n; m=n-1; iu,iw,ih,iv=0,N,2*N,3*N; M=np.zeros((3*N+m,)*2)
    Pu,Pw=p,p+4*pr            # P' = Pu u + Pw w
    s2=rf**2/(rc*1.0)[0]**0   # r^2
    # continuity: sig u = -(1/(rho r^2)) d(r^2 rho vr)/dr - kh h   (h = i vh)
    Vc=(rf[1:]**3-rf[:-1]**3)/3
    for i in range(N):
        M[iu+i,ih+i]-=kh(rc[i])
        if i<N-1: M[iu+i,iv+i]-=rf[i+1]**2*Rf[i+1]/Vc[i]/rho[i]
        if i>0: M[iu+i,iv+i-1]+=rf[i]**2*Rf[i]/Vc[i]/rho[i]
    # sig h = kh P'/rho   (sig rho vh = -i kh P' -> h=i vh)
    for i in range(N): M[ih+i,iu+i]+=kh(rc[i])*Pu[i]/rho[i]; M[ih+i,iw+i]+=kh(rc[i])*Pw[i]/rho[i]
    # radial momentum at face j
    for j in range(1,N):
        q=iv+j-1
        for i,s in((j,-1.),(j-1,1.)):
            M[q,iu+i]+=s*Pu[i]/dr/Rf[j]; M[q,iw+i]+=s*Pw[i]/dr/Rf[j]; M[q,iu+i]-=.5*gf[j]
    # energy: e(rho,T) : rho cv T sig w = -(G3-1) rho cv T (div v) - rho cv T vr dlnT/dr - divF'   (per volume; cvV=1.5p+12pr)
    cv=1.5*p+12*pr; dlT=-3*kf*Rf*F0/(4*a*c*Tf**4) ; dlR=(-gf*Rf-dlT*(Rf*Rg*Tf+4*prf))/(Rf*Rg*Tf)
    for i in range(N):
        # sig w = (G3-1)*(sig u + vr dlnrho) - vr dlnT - divF'/cv
        M[iw+i]+=(G3[i]-1)*M[iu+i]
        for j in(i,i+1):
            if 1<=j<=N-1: M[iw+i,iv+j-1]+=.5*((G3[i]-1)*dlR[j]-dlT[j])
        if adiab: continue
        D=c/(3*k[i]*rho[i]); M[iw+i,iw+i]-=diff*D*kh(rc[i])**2*4*a*T[i]**4/cv[i]
    if not adiab:
        for j in range(1,N+1):   # F'_j ; F'_0=0
            D=c/(3*kf[j]*Rf[j]); row={}
            if j<N:
                E1,E0=a*T[j]**4,a*T[j-1]**4
                row[iw+j]=-D*4*E1/dr+.5*(-ktf[j])*F0[j]; row[iw+j-1]=D*4*E0/dr+.5*(-ktf[j])*F0[j]
                row[iu+j]=row[iu+j-1]=-.5*(1+krf[j])*F0[j]
            elif topT: row[iw+j-1]=D*4*a*T[j-1]**4/(.5*dr)
            for q,x in row.items():
                M[iw+j-1,q]-=diff*rf[j]**2*x/Vc[j-1]/cv[j-1]
                if j<N: M[iw+j,q]+=diff*rf[j]**2*x/Vc[j]/cv[j]
    S,V=eig(M) if vec else (np.linalg.eigvals(M),None)
    return rc,rf,S,V,(iu,iw,ih,iv),rho
if __name__=='__main__':
    for kw in (dict(),dict(kmode='spline'),dict(adiab=True),dict(kT=0.,kR=0.),dict(n=500)):
        print(kw)
        for kn in (2,8,14,18,23,28,36,50) if not kw else (14,23,36):
            rc,rf,S,V,ix,rho=modes(kn,**kw); q=S[(S.imag>2e-5)&(S.imag<6e-4)]; q=q[np.argsort(-q.real)][:5]; o=S[abs(S.imag)<1e-12].real.max() if (abs(S.imag)<1e-12).any() else np.nan
            ac=S[S.imag>2e-3]; print(f'  kh {kn}: g-range (growth 1/s, omega):',' '.join(f'({z.real:+.2e},{z.imag:.2e})' for z in q),f'| max real mode {o:+.2e} | acoustic best',' '.join(f'({z.real:+.2e},{z.imag:.2e})' for z in ac[np.argsort(-ac.real)][:2]))
