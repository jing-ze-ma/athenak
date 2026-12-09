# linear theory + the lateral truncation of the scheme (gas: PLM(van Leer)+HLLC; radiation: mean of the two cell velocities). No fitted number.
import numpy as np,sys
from lin import *
def vl(th):
    """fundamental projection of van Leer PLM on a sinusoid with phase advance th per cell: slope factor lam (1 = central slope)"""
    ph=np.linspace(0,2*np.pi,4001)[:-1]; q=lambda n:np.cos(ph+n*th); a,b=q(0)-q(-1),q(1)-q(0); s=np.where(a*b>0,2*a*b/np.where(a+b==0,1,a+b),0.)
    c=2*np.mean(s*np.exp(-1j*ph)); return (c/(1j*np.sin(th))).real
def modes2(kn,nlat=256,r1=8.3e11,n=320,r0=6.74635e11,drag=1.,pj=1.,slip=1.,kerr=1.,diff=1.,lim='vl',vec=False,wid=0.3490658504,rad_like_gas=False,gas_like_rad=False,radpj=0.):
    rf=np.linspace(r0,r1,n+1); rc=.5*(rf[1:]+rf[:-1]); dr=rf[1]-rf[0]
    sp=[CubicSpline(np.log(ic[::4,0]),np.log(ic[::4,j])) for j in range(6)]; f=lambda j,x:np.exp(sp[j](np.log(x)))
    def st(x):
        rho=f(1,x);T=f(5,x); p=rho*Rg*T; pr=a*T**4/3; k,kt,kr=opac(T,rho,'bilinear'); return rho,T,p,pr,k,kt,kr
    rho,T,p,pr,k,kt,kr=st(rc); Rf,Tf,_,prf,kf,ktf,krf=st(rf); F0=ic[0,3]*ic[0,0]**2/rf**2; gf=GM/rf**2; Vc=(rf[1:]**3-rf[:-1]**3)/3
    th=2*np.pi*kn/nlat; dx=rc*wid/nlat; S,C=np.sin(th/2),np.cos(th/2); lam=vl(th) if lim=='vl' else lim
    ks=2*S/dx; ke=kn*2*np.pi/(wid*rc); Ag=C+lam*np.sin(th)*S/2; Ar=C
    if rad_like_gas: Ar=Ag
    if gas_like_rad: Ag=C
    if not slip: Ar=Ag
    kg=ks*Ag; kr_=ks*C; kd=ks
    if not kerr: kg=ke*Ag/Ag; kr_=ke; kd=ke; Dgc=ke; Drc=ke*(Ar/Ag)
    else: Dgc=ks*Ag; Drc=ks*Ar
    Dj=2*S**2*(1-lam*C**2)/dx; cg=np.sqrt(5/3*p/rho)
    N=n; iu,iw,ih,iv=0,N,2*N,3*N; M=np.zeros((4*N-1,)*2); I=np.arange(N); Pu,Pw=p,p+4*pr; cv=1.5*p+12*pr
    # lateral divergences as rows on (u,w,h)
    M[iu+I,ih+I]-=Dgc; M[iu+I,iu+I]-=pj*Dj*p/(rho*cg); M[iu+I,iw+I]-=pj*Dj*p/(rho*cg)
    M[iw+I,ih+I]-=(p*Dgc+4*pr*Drc)/cv; M[iw+I,iu+I]-=pj*(p+radpj*4*pr)*Dj*p/(rho*cg)/cv; M[iw+I,iw+I]-=pj*(p+radpj*4*pr)*Dj*p/(rho*cg)/cv
    M[ih+I,iu+I]+=kg*p/rho; M[ih+I,iw+I]+=(kg*p+kr_*4*pr)/rho; M[ih+I,ih+I]-=drag*Dj*cg
    dlT=-3*kf*Rf*F0/(4*a*c*Tf**4); dlR=(-gf*Rf-dlT*(Rf*Rg*Tf+4*prf))/(Rf*Rg*Tf); G3=(p+4*pr)/cv
    for i in range(N):
        for j,s in((i+1,-1.),(i,1.)):
            if 1<=j<=N-1:
                q=s*rf[j]**2*Rf[j]/Vc[i]/rho[i]; M[iu+i,iv+j-1]+=q; M[iw+i,iv+j-1]+=G3[i]*q+.5*(G3[i]*dlR[j]-dlT[j])
        if diff: M[iw+i,iw+i]-=diff*c/(3*k[i]*rho[i])*kd[i]**2*4*a*T[i]**4/cv[i]
    for j in range(1,N):
        q=iv+j-1
        for i,s in((j,-1.),(j-1,1.)): M[q,iu+i]+=s*Pu[i]/dr/Rf[j]-.5*gf[j]; M[q,iw+i]+=s*Pw[i]/dr/Rf[j]
    for j in range(1,N+1):
        D=c/(3*kf[j]*Rf[j]); row={}
        if j<N: row={iw+j:-D*4*a*T[j]**4/dr-.5*ktf[j]*F0[j],iw+j-1:D*4*a*T[j-1]**4/dr-.5*ktf[j]*F0[j],iu+j:-.5*(1+krf[j])*F0[j],iu+j-1:-.5*(1+krf[j])*F0[j]}
        else: row={iw+j-1:D*4*a*T[j-1]**4/(.5*dr)}
        for q,x in row.items():
            M[iw+j-1,q]-=diff*rf[j]**2*x/Vc[j-1]/cv[j-1]
            if j<N: M[iw+j,q]+=diff*rf[j]**2*x/Vc[j]/cv[j]
    S_,V=eig(M) if vec else (np.linalg.eigvals(M),None)
    return rc,rf,S_,V,(iu,iw,ih,iv),rho,dict(lam=lam,Ag=Ag,Ar=Ar,drag36=float(np.interp(7.089e11,rc,Dj*cg)))
def best(Z,n=3): q=Z[(Z.imag>2e-5)&(Z.imag<1e-3)]; q=q[np.argsort(-q.real)][:n]; return ' '.join(f'({z.real:+.2e},{z.imag:.2e})' for z in q)
if __name__=='__main__':
    out=[]
    def P(*x): l=' '.join(map(str,x)); print(l,flush=True); out.append(l)
    P('# (growth rate 1/s, omega 1/s) of the three fastest growing / least damped g-range modes')
    for kn in (4,8,12,16,18,20,22,23,24,26,28,32,40,50):
        o=modes2(kn); P(f'scheme kh {kn}: {best(o[2])} | max real {o[2][abs(o[2].imag)<1e-12].real.max() if (abs(o[2].imag)<1e-12).any() else 0:+.1e} | lam {o[6]["lam"]:.3f} Agas {o[6]["Ag"]:.3f} Arad {o[6]["Ar"]:.3f} drag(7.09e11) {o[6]["drag36"]:.2e}')
    for nm,kw in (('same face velocity for gas and radiation',dict(rad_like_gas=True)),('no HLLC drag on v_h',dict(drag=0.)),('no HLLC p-jump mass flux',dict(pj=0.)),('unlimited PLM',dict(lim=1.)),('512 lateral cells',dict(nlat=512)),('128 lateral cells',dict(nlat=128))):
        for kn in ((12,23,32) if nm[0]!='5' else (12,23,32,40,50)): o=modes2(kn,**kw); P(f'{nm}, kh {kn}: {best(o[2])}')
    open('/resnick/scratch/jingze/basegrow_1209/out/linear_theory_scheme.txt','w').write('\n'.join(out)+'\n')
