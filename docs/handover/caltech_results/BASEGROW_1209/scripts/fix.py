import re
s=open('/resnick/scratch/jingze/basegrow_1209/lin2.py').read()
s=s.replace("gas_like_rad=False):","gas_like_rad=False,radpj=0.):").replace("M[iw+I,iu+I]-=pj*p*Dj","M[iw+I,iu+I]-=pj*(p+radpj*4*pr)*Dj").replace("M[iw+I,iw+I]-=pj*p*Dj","M[iw+I,iw+I]-=pj*(p+radpj*4*pr)*Dj")
open('/resnick/scratch/jingze/basegrow_1209/lin2b.py','w').write(s)
from lin2b import *
out=[]
for nm,kw in (('radiation advected with the hydro mass-flux velocity F_rho/rho (van Leer)',dict(rad_like_gas=True,radpj=1.)),('same, limiter lam=0.77',dict(rad_like_gas=True,radpj=1.,lim=.77)),('same, unlimited',dict(rad_like_gas=True,radpj=1.,lim=1.)),('radiation with PLM mean velocity only (no p-jump)',dict(rad_like_gas=True))):
    l=nm+': '+' '.join(f'{k}:{best(modes2(k,n=200,**kw)[2],1)}' for k in (4,8,12,16,20,23,28,36,50)); print(l,flush=True); out.append(l)
open('/resnick/scratch/jingze/basegrow_1209/out/linear_theory_fix.txt','w').write('# growth, omega of the least damped g-range mode per kh (256 lateral cells)\n'+'\n'.join(out)+'\n')
# eigenfunction
rc,rf,S,V,(iu,iw,ih,iv),rho,_=modes2(20,n=320,vec=True); q=np.where((S.imag>1e-4)&(S.imag<3e-4))[0]; j=q[S[q].real.argmax()]; v=np.interp(rc,rf[1:-1],abs(V[iv:,j])); h=abs(V[ih:iv,j])
rcp,rfp,Sp,_,_,_,_=modes2(20,n=10) if 0 else (0,)*7
np.savez('/resnick/scratch/jingze/basegrow_1209/eig20.npz',r=rc,vr=v,vh=h,s=S[j]); print('eig kh20',S[j],'|vr| peak r',rc[v.argmax()],'vh/vr at peak',h[v.argmax()]/v.max())
