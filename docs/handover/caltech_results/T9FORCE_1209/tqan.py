# t9l62 arithmetic | harmonic: per dump force sums by shell-mean depth, max |v_r|, and F/Phi against the harmonic half-cell form at w ~ 0
import sys,glob,os,argparse,numpy as np; sys.path.insert(0,'/resnick/scratch/jingze/cand4_1209/cpu'); V='/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'; sys.path.insert(0,V); import vett, lat_chi as L, contextlib, io
T='/resnick/groups/carnegie_poc/jingze/fresh_prod_1120/tables/rosseland_mesakap_gs98_x0.70_z0.02.txt'; W='/resnick/scratch/jingze/cand4_1209/runs/'
for arm in sys.argv[1:]:
    hs=sorted(glob.glob(W+arm+'/bin/*hydro_w*.bin')); vs=sorted(glob.glob(W+arm+'/bin/*.vet.*.bin'))
    for h_,v_ in zip(hs,vs):
        with contextlib.redirect_stdout(io.StringIO()): h,deck,tab,rf,_,tu,du,ku,gm1=L.load(argparse.Namespace(dump=h_,vett=V,grid=None,table=T))
        x=vett.read_bin(v_); assert x['cycle']==h['cycle']; c=float(deck['rad_vet']['c_light']); d=h['dens'].astype(float); chi=d*ku*L.kappa(tab,gm1*h['eint']/d*tu,d*du); t=.5*chi*np.diff(rf); tau=np.cumsum((2*t.mean((0,1)))[::-1])[::-1]; E=x['vet_e'].astype(float); ad=4/3*E*h['velx']; F=x['vet_f1']-ad; P=x['vet_phi1']-ad; vol=np.diff(rf**3)/3; out=[]
        tc=np.cumsum((2*t)[...,::-1],-1)[...,::-1]
        for lo,hi in((.1,1),(1,10),(10,30),(30,100),(100,1000)): s=(tau>lo)&(tau<hi); a=(chi[...,s]*F[...,s]*vol[s]).sum()/c; b=(chi[...,s]*P[...,s]*vol[s]).sum()/c; out.append(f'{lo}-{hi}: {a:.4e} {b:.4e} missing {100*(1-a/b):+.2f}%')
        o=(tc>.1)&(tc<30); a=(chi*F*vol)[o].sum(); b=(chi*P*vol)[o].sum(); Lr=(x['vet_phi1']*rf[1:]**2).mean((0,1)); i=np.argmin(abs(tau-50))
        print(arm,'cycle',x['cycle'],'t %.5e'%x['time'],'max|v_r| %.4e (tau>1: %.4e)'%(abs(h['velx']).max(),abs(h['velx'][...,tau>1]).max()),'| own .1-30 missing %+.2f%%'%(100*(1-a/b)),'| sum chi F/c, sum chi Phi/c:',' ; '.join(out),flush=True)
        g=4*t[...,1:]*t[...,:-1]/(t[...,1:]+t[...,:-1])**2; p=np.ones_like(t); p[...,1:-1]=.5*(g[...,1:]+g[...,:-1]); q=np.sqrt(sum(x[f'vet_phi{k}'].astype(float)**2 for k in(1,2,3)))/(c*E); ok=(q<.2)&(P!=0)
        for lo,hi in((10,30),(30,100),(100,1000)):
            s=(tau>lo)&(tau<hi); m=ok[...,s]; y=(F/np.where(P==0,1,P))[...,s][m]; z=p[...,s][m]; w=abs(chi*P*vol)[...,s][m]; k=abs(y)<5; y,z,w=y[k],z[k],w[k]; ym,zm=np.average(y,weights=w),np.average(z,weights=w); cv=np.average((y-ym)*(z-zm),weights=w); print('    tau',lo,hi,f'weighted mean F/Phi {ym:.4f}, harmonic form {zm:.4f}, rms diff {np.sqrt(np.average((y-z)**2,weights=w)):.4f}, corr {cv/np.sqrt(np.average((y-ym)**2,weights=w)*np.average((z-zm)**2,weights=w)):.4f}',flush=True)
