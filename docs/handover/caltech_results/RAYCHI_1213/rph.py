import sys,io,argparse,contextlib,numpy as np
sys.path[:0]=['/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean','/resnick/scratch/jingze/bsgpatch_1213']
import lat_chi as L
TR='/resnick/groups/carnegie_poc/jingze/fresh_prod_1120/bsg/rosseland_mesakap_gs98_x0.70_z0.008.txt'; RS=6.957e10
for name,f in (('B3h (ci92)','/resnick/scratch/jingze/box122_1213/B3h_end/bsg3d.hydro_w.00064.bin'),('B5 (raychi)','/resnick/scratch/jingze/raychi_1213/B5_end/bsg3d.hydro_w.00001.bin')):
    with contextlib.redirect_stdout(io.StringIO()):
        h,deck,tab,rf,_,tu,du,ku,gm1=L.load(argparse.Namespace(dump=f,vett='/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean',grid=None,table=TR))
    rho=h['dens'].astype(float); T=gm1*h['eint']/rho*tu; chi=rho*ku*L.kappa(tab,T,rho*du); dtau=chi*np.diff(rf)[None,None,:]
    tau=np.cumsum(dtau[...,::-1],axis=-1)[...,::-1]   # tau from the top down to the inner face of each cell
    r=0.5*(rf[1:]+rf[:-1]); idx=np.argmax(tau<2/3,axis=-1)  # first cell (from inside) whose top-down tau < 2/3
    rph=rf[idx]   # its inner face ~ where tau crosses 2/3
    print('%s: R_ph (tau_R=2/3 from the top) median %.5g, p5 %.5g, p95 %.5g (code length units); x1 range %.4g-%.4g'%(name,np.median(rph),np.percentile(rph,5),np.percentile(rph,95),rf[0],rf[-1]))
