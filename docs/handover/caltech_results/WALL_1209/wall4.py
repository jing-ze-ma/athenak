# 09gk 3+4: LABEL TABLE GRID HYDRO VET : row 1 - row 2 of phi_r
import sys,argparse,contextlib,io,os,numpy as np; sys.path.insert(0,'.'); V='/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'; sys.path.insert(0,V); import vett,lat_chi as L
lab,T_,G_,H,X=sys.argv[1:6]
with contextlib.redirect_stdout(io.StringIO()): h,deck,tab,rf,_,tu,du,ku,gm1=L.load(argparse.Namespace(dump=H,vett=V,grid=None if G_=='-' else G_,table=T_))
x=vett.read_bin(X); assert x['cycle']==h['cycle'],(x['cycle'],h['cycle']); d=h['dens'].astype(float); chi=d*ku*L.kappa(tab,gm1*h['eint']/d*tu,d*du); tau=np.cumsum((chi.mean((0,1))*np.diff(rf))[::-1])[::-1]; n2=d.shape[1]; mid=slice(n2//4,3*n2//4); o=[]
for lo,hi in((3,10),(1,3),(.1,1)):
    s=(tau>lo)&(tau<=hi)
    if not s.any(): o.append(f'tau {lo}-{hi}: no shell'); continue
    z=[]
    for k in('vet_phi1','vet_e'):
        m=x[k].astype(float).mean(0)[:,s]; mm=np.abs(m[mid].mean(0)); dd=np.sqrt((np.diff(m[mid],axis=0)**2).mean(0))+1e-300; z+=[f'{100*np.mean((m[a]-m[b])/mm):+.1f} % ({np.mean((m[a]-m[b])/dd):+.1f})' for a,b in((0,1),(n2-1,n2-2))]
    o.append(f'tau {lo}-{hi} ({s.sum()} sh): phi_r lo {z[0]} hi {z[1]}; E lo {z[2]} hi {z[3]}')
print(f"{lab}: cycle {h['cycle']} t {h['time']:.3e} |",' | '.join(o),flush=True)
