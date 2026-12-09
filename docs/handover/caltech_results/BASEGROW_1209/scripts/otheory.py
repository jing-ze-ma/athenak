import numpy as np,lin2b as L
from scipy.interpolate import RegularGridInterpolator as RGI
Q='/resnick/groups/carnegie_poc/jingze/fresh_prod_1120/'; out=[]
import lin
def tabl(f): v=np.array([float(x) for x in open(f) if x.strip() and x[0]!='#'][:217*421]).reshape(217,421); return RGI((lin.lT,lin.lD),v)
def P(*x): l=' '.join(map(str,x)); print(l,flush=True); out.append(l)
P('# linear theory with the lateral truncation of the scheme, van Leer limiter; amplitude growth rate [1/s] of the fastest g-range mode / its omega, against wavelength in cells')
S={'m35mms':(Q+'m35mms/ic_m35mms.txt',4.6449357021e27,.6215,.34906585,256,6.74635e11,8.3e11,'tables/rosseland_mesakap_gs98_x0.70_z0.02.txt'),
'm35zams':(Q+'m35zams/ic_m35zams_ideal.txt',4.6449357021e27,.622,.064,128,4.7294e11,5.27e11,'tables/rosseland_mesakap_gs98_x0.70_z0.02.txt'),
't9l62':(Q+'t9l62/ic_t9l62_LIC.txt',7.4033817458e27,.674,np.pi/2,256,1.6850984345e12,2.4e12,'tables/rosseland_mesakap_gs98_x0.70_z0.02.txt'),
'bsg, 128 lateral cells per pi/3 (C deck: layer factor 2 below 2.435e12)':(Q+'bsg/ic_ma2026_f0.txt',2.62502e27,.62,np.pi/3,128,1.3914e12,2.35e12,'bsg/rosseland_mesakap_gs98_x0.70_z0.008.txt'),
'bsg, 256 lateral cells':(Q+'bsg/ic_ma2026_f0.txt',2.62502e27,.62,np.pi/3,256,1.3914e12,2.35e12,'bsg/rosseland_mesakap_gs98_x0.70_z0.008.txt')}
for n,(f,gm,mu,wid,nl,r0,r1,tb) in S.items():
    d=np.loadtxt(f,comments='#'); d=d[np.r_[True,np.diff(d[:,0])>0]]; st=max(1,len(d)//10000); 
    g=np.exp(np.linspace(np.log(d[0,0]),np.log(min(d[-1,0],1.3*r1)),40001)); L.ic=np.c_[g,*[np.exp(np.interp(g,d[:,0],np.log(np.maximum(d[:,j],1e-300)))) for j in range(1,6)]]
    L.GM=gm; L.Rg=lin.kb/(mu*1.66053906660e-24); lin.tab=tabl(Q+tb)
    for nm,kw in (('scheme',dict()),('equal face velocities',dict(rad_like_gas=True,radpj=1.))):
        l=[]
        for w in (6,7,8,9.5,11,13,16,20,28,40):
            Z=L.modes2(nl/w,nlat=nl,r0=r0,r1=r1,n=200,wid=wid,**kw)[2]; N=3e-3; q=Z[(Z.imag>3e-6)&(Z.imag<N)]; z=q[q.real.argmax()]; l.append(f'{w}:{z.real:+.1e}/{z.imag:.1e}')
        P(n,'|',nm,'|',' '.join(l))
open('/resnick/scratch/jingze/basegrow_1209/out/other_stars_theory.txt','w').write('\n'.join(out)+'\n')
