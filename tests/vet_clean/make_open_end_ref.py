"""the exact light of open_end_sp (ref/references.json): time-dependent isotropic scattering in a
spherical shell between two isotropic baths, by lines on a fine radial grid, backward Euler in many
small steps; the lines' f and boundary ratios speed up the source iteration (not the code's
algorithm).  python3 make_open_end_ref.py RADII GROWTH TIME -> ex_RADII_GROWTH.pkl (J, 10 H)"""
import pickle
import sys
import numpy as np
from transfer1d import tridiag
def solve(n, g, times, r0=3., r1=5., chi=30., c=10., e0=3., nc=200):
    # nodes crowded at both ends
    x=np.linspace(-1,1,n); r=0.5*(r0+r1)+0.5*(r1-r0)*np.tanh(2.6*x)/np.tanh(2.6)
    m=np.linspace(0,1,nc); p=np.concatenate([r0*np.sqrt(1-m[::-1]**2),r[1:]])
    mus=[np.sqrt(np.maximum(1-(p[:nc+i]/r[i])**2,0)) for i in range(n)]
    im=[np.full(nc+i,e0) for i in range(n)]; ip=[np.full(nc+i,e0) for i in range(n)]
    J=np.full(n,e0); H=np.zeros(n); f=np.full(n,1/3.); ho=.5; hi=.5
    rm=.5*(r[1:]+r[:-1]); vol=np.empty(n); vol[1:-1]=(rm[1:]**3-rm[:-1]**3)/3; vol[0]=(rm[0]**3-r0**3)/3; vol[-1]=(r1**3-rm[-1]**3)/3
    dr=np.diff(r)
    t=0.; dt=2e-7; out={}; T=sorted(times); Hf=np.zeros(n-1); nit=0; ns=0
    while T:
        d=min(dt,T[0]-t); last=(d>=T[0]-t-1e-15)
        a=1/(c*d); ct=chi+a; im0,ip0,J0,Hf0=im,ip,J.copy(),Hf.copy()
        for it in range(60):
            q=np.concatenate([[0],np.cumsum(.5*(((3*f-1)/(f*r))[1:]+((3*f-1)/(f*r))[:-1])*dr)])
            A=f*np.ones(n); qm=.5*(q[1:]+q[:-1]); up=np.exp(q[1:]-qm)*A[1:]; lo=np.exp(q[:-1]-qm)*A[:-1]
            w=rm**2/(ct*dr); h0=a*Hf0/ct*rm**2
            ab=np.zeros((3,n)); ab[1]=a*vol; rhs=a*vol*J0
            ab[1,:-1]+=w*lo; ab[1,1:]+=w*up; ab[0,1:]=-w*up; ab[2,:-1]=-w*lo
            rhs[:-1]-=h0; rhs[1:]+=h0
            ab[1,-1]+=r1**2*ho; rhs[-1]+=r1**2*.25; ab[1,0]+=r0**2*hi; rhs[0]+=r0**2*.25
            Jn=tridiag(ab,rhs); Hf=(a*Hf0-(up*Jn[1:]-lo*Jn[:-1])/dr)/ct
            im=[None]*n; ip=[None]*n; im[-1]=np.ones(nc+n-1); K=np.empty(n); Jr=np.empty(n); Hr=np.empty(n)
            def st(i0,i1,k,I,sg,old):
                s=np.abs(r[i0]*mus[i0][:k]-r[i1]*mus[i1][:k])*ct
                S0=(chi*Jn[i0]+a*old[i0][:k])/ct; S1=(chi*Jn[i1]+a*old[i1][:k])/ct
                e=-np.expm1(-s); w=np.where(s>1e-3,1-e/np.where(s>0,s,1),s/2-s*s/6+s**3/24)
                return I*(1-e)+S1*w+S0*(e-w)
            for i in range(n-2,-1,-1): im[i]=st(i+1,i,nc+i,im[i+1][:nc+i],-1,im0)
            ip[0]=np.ones(nc)
            for i in range(1,n): ip[i]=np.append(st(i-1,i,nc+i-1,ip[i-1],1,ip0),im[i][-1])
            for i in range(n):
                u=mus[i]; du=u[:-1]-u[1:]; I=ip[i]+im[i]; D=ip[i]-im[i]
                Jr[i]=.25*((I[1:]+I[:-1])*du).sum()
                for X,Y,W in ((Hr,D,u),(K,I,u*u)): y=Y*W; X[i]=.25*((y[1:]+y[:-1])*du).sum()
            fn=K/Jr; ho=(Hr[-1]+.25)/Jr[-1]; hi=(.25-Hr[0])/Jr[0]
            ch=max(abs(fn-f).max(),abs(Jn-J).max()/3); f=fn; J=Jn; nit+=1
            if ch<1e-7: break
        t+=d; ns+=1
        if last:
            out[T.pop(0)]=dict(r=r,J=J.copy(),Jr=Jr.copy(),H=Hr*c,rm=rm,Hf=Hf*c)
        dt*=1+g
    print('n',n,'g',g,'steps',ns,'passes',nit,flush=True)
    return out
if __name__=='__main__':
    n,g=int(sys.argv[1]),float(sys.argv[2]); ts=[float(x) for x in sys.argv[3].split(',')]
    pickle.dump(solve(n,g,ts),open('ex_%d_%g.pkl'%(n,g),'wb'))
