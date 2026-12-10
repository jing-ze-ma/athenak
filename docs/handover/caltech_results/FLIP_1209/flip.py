# 09fa: flip.py STAR(m35|t9): sign-alternating part of E per cycle; s(n)=[y(n)-2y(n-1)+y(n-2)]/4, y(n)=E(n)/E(n-1)-1; lateral shell median removed; y only from the 3rd cycle after the restart on
import sys,glob,numpy as np; sys.path.insert(0,'/resnick/scratch/jingze/cand4_1209/cpu'); V='/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'; sys.path.insert(0,V); import vett,lat_chi as L,argparse,contextlib,io
W='/resnick/scratch/jingze/cand4_1209/runs/'; T='/resnick/groups/carnegie_poc/jingze/fresh_prod_1120/tables/rosseland_mesakap_gs98_x0.70_z0.02.txt'; S=sys.argv[1]; c0={'m35':157890,'t9':32053}[S]; hd={'m35':W+'P_m/bin/m35mms.hydro_w.00439.bin','t9':sorted(glob.glob(W+'tq2_a/bin/*hydro_w*.bin'))[-1]}[S]; TL=128
with contextlib.redirect_stdout(io.StringIO()): h,deck,tab,rf,_,tu,du,ku,gm1=L.load(argparse.Namespace(dump=hd,vett=V,grid=None,table=T))
d=h['dens'].astype(float); chi=(d*ku*L.kappa(tab,gm1*h['eint']/d*tu,d*du)).mean((0,1)); tau=np.cumsum((chi*np.diff(rf))[::-1])[::-1]; A={}
def where(j,k):
    e=lambda q:min(q%TL,TL-1-q%TL)<=1
    return 'corner' if e(j) and e(k) else ('edge' if e(j) or e(k) else 'neither')
for a in('old','new'):
    E={}
    for f in sorted(glob.glob(f'{W}fl_{S}_{a}/bin/*.vet_e.*.bin')+glob.glob(f'{W}fl_{S}_{a}/bin/*.vet.*.bin')):
        x=vett.read_bin(f); E[int(x['cycle'])-c0]=x['vet_e']
    n=sorted(E); print('##',S,a,'cycles after the restart',n,E[n[-1]].dtype,E[n[-1]].shape,flush=True); y={}; R={}; P={}; Q={}
    for m in n:
        if m>=3 and m-1 in E: y[m]=E[m]/E[m-1]-1
        if m in y and m-1 in y and m-2 in y:
            s=.25*(y[m]-2*y[m-1]+y[m-2]); s-=np.median(s.reshape(-1,s.shape[-1]),0); b=np.abs(s).reshape(-1,s.shape[-1]); P[m]=b.argmax(0); R[m]=b.max(0); Q[m]=np.sqrt((b*b).mean(0)); y.pop(m-2); w=np.argsort(R[m])[::-1][:5]
            for i in w: k,j=divmod(int(P[m][i]),s.shape[1]); print(f'  n {m} shell {i} tau {tau[i]:.3g} a {R[m][i]:.3e} rms {Q[m][i]:.2e} (j,k) ({j},{k}) {where(j,k)} s {s[k,j,i]:+.2e}')
        if m-2 in E: E.pop(m-2)
    A[a]=R; ms=sorted(R); g=[(R[q+1].max()/R[q].max()) for q in ms[:-1]]; print('  largest a per cycle',' '.join(f'{R[q].max():.2e}' for q in ms),'| gamma',' '.join('%.2f'%q for q in g)); z=R[ms[-1]]>1e-4; print('  shells with a > 1e-4 at the last cycle',int(z.sum()),'| of all shells: median growth last/first',float(np.median(R[ms[-1]]/np.maximum(R[ms[0]],1e-300))))
ms=sorted(set(A['old'])&set(A['new'])); print('## new against old')
for m in ms: o,w=A['old'][m],A['new'][m]; z=w>1e-4; b=z&(w>2*o); print(f'  n {m}: shells new a > 1e-4: {z.sum()}; of these new > 2 old: {b.sum()}',[(int(i),float('%.2g'%tau[i]),float('%.2e'%w[i]),float('%.2e'%o[i])) for i in np.where(b)[0][np.argsort((w/np.maximum(o,1e-300))[b])[::-1]][:6]],'largest ratio %.2f'%((w/np.maximum(o,1e-300))[z].max() if z.any() else 0))
for a in('old','new'): z=A[a][ms[-1]]>1e-4; print('  growth over the cycles in shells with a > 1e-4, last/first:',a,np.round(np.percentile((A[a][ms[-1]]/A[a][ms[0]])[z],(0,50,90,100)),3) if z.any() else None)
