# 09i128: gas T and opacity alternation at the BSGF flipping cells (onset, cut_30000.npz = rerun 30000-30018 hydro_w + vet every cycle)
import sys,io,argparse,contextlib,numpy as np
sys.path[:0]=['/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean','/resnick/scratch/jingze/bsgpatch_1213']
import lat_chi as L
G='/resnick/groups/carnegie_poc/jingze/fresh_prod_1120/bsg/'; TR=G+'rosseland_mesakap_gs98_x0.70_z0.008.txt'; TP=G+'planck_ext2_gs98_x0.70_z0.008.txt'
with contextlib.redirect_stdout(io.StringIO()):
    h,deck,tab,rf,_,tu,du,ku,gm1=L.load(argparse.Namespace(dump='/resnick/scratch/jingze/long_1212/runs/BSGF/bin/win/bsg3d.hydro_w.W30000.bin',vett='/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean',grid=None,table=TR))
tabP=L.read_table(TP)
z=np.load('cut_30000.npz'); cells=z['cells']; rho=z['hydro_w_dens'].astype(float); ei=z['hydro_w_eint'].astype(float); E=z['vet_vet_e'].astype(float)
T=gm1*ei/rho*tu; D=rho*du
kR=L.kappa(tab,T,D); kP=L.kappa(tabP,T,D); dlk=lambda t,T,D:(np.log(L.kappa(t,T*1.01,D))-np.log(L.kappa(t,T/1.01,D)))/(2*np.log(1.01))
sR=dlk(tab,T,D); sP=dlk(tabP,T,D)
onset=set()
for l in open('fc30_BSGF.txt'):
    if l[0]=='#': continue
    p=l.split(); k,j,i,fc=map(int,p[:4])
    if i<160 and fc<=16: onset.add((k,j,i))
cidx={tuple(c):n for n,c in enumerate(cells)}
def stats(sel):   # sel: list of (cell index, a, b, c) box positions
    out=[]
    for n,a,b,c in sel:
        lt=np.log(T[:,n,a,b,c]); le=np.log(E[:,n,a,b,c]); dt=np.diff(lt); de=np.diff(le)
        alt=sum(1 for x,y in zip(dt,dt[1:]) if x*y<0)
        ph=np.corrcoef(dt,de)[0,1] if dt.std()>0 and de.std()>0 else np.nan
        out.append((alt,np.median(np.abs(dt)),ph,T[0,n,a,b,c],kR[0,n,a,b,c],kP[0,n,a,b,c],sR[0,n,a,b,c],sP[0,n,a,b,c],np.median(np.abs(de))))
    return np.array(out)
flip=[(cidx[c],1,1,2) for c in onset if c in cidx]
# contrast: box neighbours (same shell, lateral offsets) whose global cell is not a flip cell of any window
allflip={tuple(map(int,l.split()[:3])) for l in open('fc30_BSGF.txt') if l[0]!='#'}
cont=[]
for n,(k,j,i) in enumerate(cells):
    if i>=160: continue
    for a in (0,2):
        for b in (0,2):
            if (k+a-1,j+b-1,i) not in allflip: cont.append((n,a,b,2))
for name,sel in (('onset flip cells (deep, windows 30001-30016)',flip),('non-flipping same-shell neighbours',cont)):
    s=stats(sel)
    if len(s)==0: print(name,': none'); continue
    print('%s: %d cells over 18 steps'%(name,len(s)))
    print('  T step-to-step sign changes of dlnT: median %d of 17 (p90 %d); |dlnT| median %.2e; |dlnE| median %.2e; corr(dlnT,dlnE) median %.2f (in phase > 0)'%(np.median(s[:,0]),np.percentile(s[:,0],90),np.median(s[:,1]),np.median(s[:,8]),np.nanmedian(s[:,2])))
    print('  T median %.4g K; kappa_R %.3g, kappa_P %.3g (cm2/g, table); dln kappa_R/dlnT median %.2f (p10 %.2f p90 %.2f); dln kappa_P/dlnT median %.2f; kappa_P/kappa_R median %.3g'%(np.median(s[:,3]),np.median(s[:,4]),np.median(s[:,5]),np.median(s[:,6]),np.percentile(s[:,6],10),np.percentile(s[:,6],90),np.median(s[:,7]),np.median(s[:,5]/s[:,4])))
