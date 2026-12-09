# 1-D heat diffusion driven by the measured wave flux: how much of it reaches the convection zone, and when
from c6 import *
import lin, sys
from lin import opac
def run(tag,rcut,rcz,pre,tend,out):
    D=load(tag); r=D['xv']; xf=D['xf']; n=np.searchsorted(r,rcz); q=(D['t']>pre[0])&(D['t']<pre[1]); g=lambda k:D[k][q].mean(0)[:n]; rho,p,E=g('rho'),g('p'),g('E'); T=p/rho*D['par'][5]; pr=E/3; k,kT,kR=opac(T,rho,'bilinear'); c=2.998e10; F0=D['F0'][:n]
    cpV=1.5*p+12*pr+(p+4*pr)**2/p; Dc=c/(3*k*rho); m=D['Qhi'].shape[1]; Fw=np.zeros((len(D['t']),n+1)); X=D['Qhi'][:,:min(m,n)].copy(); X[:,r[:X.shape[1]]>rcut]=0; X[D['t']<pre[1]*.8]=0
    j=X.shape[1]; Fw[:,1:j]=.5*(X[:,1:]+X[:,:-1]); rf=xf[:n+1]; V=D['V'][:n]; dr=np.diff(r[:n])
    A=np.zeros((n,n)); a1=-(1+kR)*(-(p+4*pr)/p)-kT   # F' part from opacity at constant P
    for f in range(1,n+1):
        row=np.zeros(n)
        if f<n: Df=.5*(Dc[f]+Dc[f-1]); row[f]-=Df*4*E[f]/dr[f-1]; row[f-1]+=Df*4*E[f-1]/dr[f-1]; row[f]+=.5*F0[f]*a1[f]; row[f-1]+=.5*F0[f]*a1[f-1]
        else: row[n-1]+=Dc[n-1]*4*E[n-1]/(xf[n]-r[n-1])
        A[f-1]-=rf[f]**2*row/V[f-1]/cpV[f-1]
        if f<n: A[f]+=rf[f]**2*row/V[f]/cpV[f]
        else: top=row
    t=pre[1]*.8; dt=(tend-t)/1500; w=np.zeros(n); M=np.linalg.inv(np.eye(n)-dt*A); TT=[];FT=[];W=[]
    for s in range(1500):
        t+=dt; fw=np.array([np.interp(t,D['t'],Fw[:,i]) for i in range(n+1)]) if s%5==0 else fw; src=-(rf[1:]**2*fw[1:]-rf[:-1]**2*fw[:-1])/V/cpV; w=M@(w+dt*src); TT.append(t);FT.append(top@w/F0[-1]);W.append(w.copy())
    TT=np.array(TT);FT=np.array(FT);W=np.array(W); L=D['par'][6]*xf[0]**2
    I=np.searchsorted(r,np.median(D['rshare'][D['share']>.1])); cum=np.trapezoid(np.interp(TT,D['t'],D['share']),TT) if hasattr(np,'trapezoid') else np.trapz(np.interp(TT,D['t'],D['share']),TT)
    hc=(cpV*V)[I:].sum()/L; l=[f'## {tag}: wave at r {r[I]:.3e}; layer up to the convection zone {rcz:.3e}; heat content (rho c_p T) between them / L = {hc:.2e} s; diffusion time (r-distance)^2/chi: {((rcz-r[I])**2/np.median((Dc*4*E/cpV)[I:])):.1e} s (median chi {np.median((Dc*4*E/cpV)[I:]):.1e})',f'   energy moved by the wave by {tend:.2e} s: {cum:.2e} s x L = {cum/hc:.1e} of that heat content; run time {tend:.1e} s x L']
    for tt in np.linspace(pre[1],tend,8): i=abs(TT-tt).argmin(); l.append(f'   t {tt:.2e}: predicted change of the flux entering the convection zone {FT[i]:+.2e} of F; |dT/T| max {abs(W[i]).max():.1e} at {r[abs(W[i]).argmax()]:.3e}; dT/T at 25/50/75 % of the way up {" ".join(f"{W[i][int(I+(n-I)*x)]:+.1e}" for x in(.25,.5,.75))}')
    q2=(D['t']>tend-.06*tend)&(D['t']<=tend); mT=np.log(D['p']/D['rho']); s0=D['s'][q].mean(0)[:n]; s1=D['s'][q2].mean(0)[:n]; cpk=cpV/p; l.append('   check, entropy change / c_p against the model at the end: '+' '.join(f"r={r[i]:.2e}: {(s1-s0)[i]/cpk[i]:+.1e} / {W[-1][i]:+.1e}" for i in np.linspace(2,n-3,9).astype(int)))
    print('\n'.join(l)); open(B+'out/'+out,'w').write('\n'.join(l)+'\n'); np.savez(B+f'diff_{tag}.npz',t=TT,F=FT,r=r[:n],W=W[-1])
if 't9' in sys.argv: run('t9',2.2e12,2.64e12,(1.14e6,1.43e6),2.682e6,'diffusion_t9l62.txt')
if 'ext' in sys.argv: run('t9',2.2e12,2.64e12,(1.14e6,1.43e6),1.2e7,'diffusion_t9l62_extended.txt'); run('mmO',7.7e11,8.75e11,(3.8e5,6.0e5),4e6,'diffusion_m35mms_extended.txt')
if 't9mlt' in sys.argv: run('t9mlt',2.2e12,2.6e12,(1.1e6,1.49e6),3.628e6,'diffusion_t9mlt.txt')
if 'mmO' in sys.argv: run('mmO',7.7e11,8.75e11,(3.8e5,6.0e5),1.2096e6,'diffusion_m35mms.txt')
