# 09i130 B3h: gas T / E alternation and opacity at the PEAK flip cells (windows 30042-30057) vs non-flipping same-shell box cells
import sys,io,argparse,contextlib,numpy as np
sys.path[:0]=['/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean','/resnick/scratch/jingze/bsgpatch_1213']
import lat_chi as L
G='/resnick/groups/carnegie_poc/jingze/fresh_prod_1120/bsg/'; TR=G+'rosseland_mesakap_gs98_x0.70_z0.008.txt'; TP=G+'planck_ext2_gs98_x0.70_z0.008.txt'
with contextlib.redirect_stdout(io.StringIO()):
    h,deck,tab,rf,_,tu,du,ku,gm1=L.load(argparse.Namespace(dump='/resnick/scratch/jingze/long_1212/runs/BSGF/bin/win/bsg3d.hydro_w.W30000.bin',vett='/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean',grid=None,table=TR))
tabP=L.read_table(TP)
z=np.load('box_h_B3h.npz'); cy=z['cycles']; rho=z['dens']; ei=z['eint']; E=z['vet_e']; T=gm1*ei/rho*tu; D=rho*du
peak=set(); anyf=set()
for l in open('box_s_B3.txt'):
    if l[0]=='#': continue
    w,k,j,i,s=l.split(); w0=int(w.split('-')[0]); c=(int(k)-176,int(j)-136,int(i)-150)
    if abs(float(s))>.05:
        anyf.add(c)
        if w0>=30042: peak.add(c)
sel=(cy>=30041)&(cy<=30057)
def dl(t,T,D): return (np.log(L.kappa(t,T*1.01,D))-np.log(L.kappa(t,T/1.01,D)))/(2*np.log(1.01))
def row(cells):
    r=[]
    for (a,b,c) in cells:
        lt=np.log(T[sel,a,b,c]); le=np.log(E[sel,a,b,c]); dt=np.diff(lt); de=np.diff(le)
        alt=sum(1 for x,y in zip(dt,dt[1:]) if x*y<0); ph=np.corrcoef(dt,de)[0,1] if dt.std()>0 and de.std()>0 else np.nan
        t0=T[sel,a,b,c][0]; d0=D[sel,a,b,c][0]
        r.append((alt,np.median(np.abs(dt)),np.median(np.abs(de)),ph,t0,L.kappa(tab,t0,d0),L.kappa(tabP,t0,d0),dl(tab,t0,d0),dl(tabP,t0,d0)))
    return np.array(r)
shells={c[2] for c in peak}
cont=[(a,b,c) for a in range(7) for b in range(9) for c in shells if (a,b,c) not in anyf]
n=int(sel.sum())-1
for name,cells in (('peak flip cells (30042-30057)',sorted(peak)),('non-flipping same-shell box cells',cont)):
    s=row(cells); print('%s: %d cells over %d steps (30041-30057)'%(name,len(s),n))
    print('  sign changes of dlnT: median %d of %d (p90 %d); |dlnT| median %.2e; |dlnE| median %.2e; corr(dlnT,dlnE) median %.2f'%(np.median(s[:,0]),n-1,np.percentile(s[:,0],90),np.median(s[:,1]),np.median(s[:,2]),np.nanmedian(s[:,3])))
    print('  T median %.4g K; kappa_R %.3g, kappa_P %.3g cm2/g; kappa_P/kappa_R %.3g; dln kR/dlnT %.2f; dln kP/dlnT %.2f'%(np.median(s[:,4]),np.median(s[:,5]),np.median(s[:,6]),np.median(s[:,6]/s[:,5]),np.median(s[:,7]),np.median(s[:,8])))
