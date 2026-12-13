# 09i120: per deep flip cell of the 30000 window: full-cell radial tau, radial log-tau drop per cell, thin|thick contrast, |F|/cE, at W30000 and W25000 (same cells)
import sys,io,argparse,contextlib,numpy as np
sys.path[:0]=['/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean','/resnick/scratch/jingze/bsgpatch_1213']
import vett, rd, lat_chi as L
TB='/resnick/groups/carnegie_poc/jingze/fresh_prod_1120/bsg/rosseland_mesakap_gs98_x0.70_z0.008.txt'; vdir='/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'; c=2.99792458e10
def state(f,g):
    with contextlib.redirect_stdout(io.StringIO()):
        h,deck,tab,rf,_,tu,du,ku,gm1=L.load(argparse.Namespace(dump=f,vett=vdir,grid=None,table=TB))
    z=rd.one_cell(vett.read_bin(g)); rho=h['dens'].astype(float); T=gm1*h['eint']/rho*tu; chi=rho*ku*L.kappa(tab,T,rho*du)
    tau=chi*np.diff(rf)[None,None,:]; E=z['vet_e'].astype(float); F=np.sqrt(sum(z['vet_f%d'%d].astype(float)**2 for d in (1,2,3)))
    return tau,F/(c*E),T,rho
cells=[tuple(map(int,l.split()[:3])) for l in open('fc30_BSGF.txt') if not l.startswith('#')]
deep=sorted({x for x in cells if x[2]<160}); print('deep flip cells (distinct):',len(deep))
W='/resnick/scratch/jingze/long_1212/runs/BSGF/bin/win/bsg3d.%s.W%d.bin'
res={}
for w in (30000,25000):
    tau,f,T,rho=state(W%('hydro_w',w),W%('vet',w)); rows=[]
    for k,j,i in deep:
        t0,t1=tau[k,j,i],tau[k,j,i+1]; dl=np.log(t0/t1); thin=(min(t0,t1)<1<=max(t0,t1)) or t0/t1>10
        rows.append((k,j,i,t0,dl,thin,f[k,j,i],T[k,j,i],rho[k,j,i]))
    res[w]=rows; a=np.array([r[3] for r in rows]); d=np.array([r[4] for r in rows]); fl=np.array([r[6] for r in rows])
    print('W%d: tau_cell median %.3g (min %.3g max %.3g); dln tau per cell median %.3f (max %.3f); cells at a thin|thick contrast (tau crosses 1 or ratio>10): %d of %d; |F|/cE median %.3g max %.3g'%(w,np.median(a),a.min(),a.max(),np.median(d),d.max(),sum(r[5] for r in rows),len(rows),np.median(fl),fl.max()))
    shells=sorted({r[2] for r in rows})
    for s in shells:
        q=[r for r in rows if r[2]==s]; print('   shell %d: %d cells, tau median %.3g, dlntau median %.2f, |F|/cE median %.3g, T median %.3g'%(s,len(q),np.median([r[3] for r in q]),np.median([r[4] for r in q]),np.median([r[6] for r in q]),np.median([r[7] for r in q])))
with open('tau120.txt','w') as o:
    o.write('# k j shell | W30000: tau_cell dlntau thin|thick |F|/cE T rho | W25000: same\n')
    for a,b in zip(res[30000],res[25000]): o.write('%d %d %d | %.4g %.3f %d %.3g %.4g %.4g | %.4g %.3f %d %.3g %.4g %.4g\n'%(a[0],a[1],a[2],a[3],a[4],a[5],a[6],a[7],a[8],b[3],b[4],b[5],b[6],b[7],b[8]))
