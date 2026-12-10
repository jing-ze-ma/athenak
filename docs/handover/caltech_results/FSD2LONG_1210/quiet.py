# quiet.py t9 | m35: 09hi's counts. opaque = chi dr >= 10 at the start, one list; minima = E below all six neighbours; flips |s| > .05 (8 cycles, less shell median); steps = |ln E_n/E_n-1| less shell median
import sys,glob,re,argparse,contextlib,io,numpy as np; V='/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'; sys.path[:0]=[V,'.']; import vett,lat_chi as L
T_='/resnick/groups/carnegie_poc/jingze/fresh_prod_1120/tables/rosseland_mesakap_gs98_x0.70_z0.02.txt'; S='/resnick/scratch/jingze/'; cy=lambda p:int(re.search(rb'cycle=\s*(\d+)',open(p,'rb').read(4096))[1])
def dumps(D,v,c0): return {cy(p)-c0:p for d in D for p in sorted(glob.glob(d+f'/bin/*.{v}.*.bin'))}
def depth(p):
    with contextlib.redirect_stdout(io.StringIO()): h,deck,tab,rf,_,tu,du,ku,gm1=L.load(argparse.Namespace(dump=p,vett=V,grid=None,table=T_))
    d=h['dens'].astype(float); k=ku*L.kappa(tab,gm1*h['eint']/d*tu,d*du); return h,deck,rf,d*k,d*k*np.diff(rf)
if sys.argv[1]=='t9': c0=32253; R={'sw2':[S+'sweeps_1210/runs/sw2','runs/sw2L'],'fsd2':[S+'facesurf_1210/runs/fsd2','runs/fsd2L']}; W=(41,49,57,65,73,81,89,97,105,113); J=(105,113); end=120; first=dumps([S+'cand4_1209/runs/t9fin6'],'hydro_w',c0)[0]; cut=160
else: c0=159590; R={'sw2':['runs/m_sw2_1','runs/m_sw2_2'],'fsd2':['runs/m_fsd2_1','runs/m_fsd2_2']}; W=J=(185,193); end=200; first=dumps(['runs/m_sw2_1'],'hydro_w',c0)[1]; cut=0
h0,deck,rf,chi0,t0=depth(first); op=t0>=10; nper=deck['mesh']['ix2_bc']=='periodic'
def low(E):
    m=np.full(E.shape,np.inf)
    for ax in(0,1):
        for s in(1,-1): m=np.minimum(m,np.roll(E,s,ax))
    m[...,1:]=np.minimum(m[...,1:],E[...,:-1]); m[...,:-1]=np.minimum(m[...,:-1],E[...,1:]); q=E/m; q[...,[0,-1]]=9; return q
print('start cycle',c0,'opaque cells',int(op.sum()),'theta periodic',nper); M={}
for a,D in R.items():
    f=dumps(D,'vet_e',c0); E=lambda n:vett.read_bin(f[n])['vet_e'].astype(float); fl={}
    if end not in f: print(a,'no vet_e at',end); continue
    for n in sorted({x for x in(40,80,100,end) if x in f}):
        q=low(E(n)); b=op&(q<1); print(f'{a} cycle {n}: opaque cells below all six {int(b.sum())}, by > 5 % {int((op&(q<.95)).sum())}, by > 2x {int((op&(q<.5)).sum())}'); 
    print('   at the end, by > 5 %:',' '.join(f'{tuple(int(v) for v in c)}:{q[tuple(c)]:.2f}(chi dr {t0[tuple(c)]:.0f})' for c in np.argwhere(op&(q<.95))[:20])); qE=q; nm=(175,32,149)
    if sys.argv[1]=='t9':
        bad=[n for n in sorted(f) if n>40 and (lambda e:e[nm]<min(e[174,32,149],e[176,32,149],e[175,31,149],e[175,33,149],e[175,32,148],e[175,32,150]))(E(n))]; print('   cell',nm,'below all six in',len(bad),'of cycles 41-120; E at 40 80 120: %.3g %.3g %.3g'%tuple(E(n)[nm] for n in(40,80,120)))
    for w in W:
        if w-1 not in f: continue
        s=0.; st=0.; e0=E(w-1)
        for n in range(w,w+8): e=E(n); y=np.log(e/e0); e0=e; s=s+(-1)**n*y/8; st=np.maximum(st,np.abs(y-np.median(y.reshape(-1,y.shape[-1]),0)))
        s=np.abs(s-np.median(s.reshape(-1,s.shape[-1]),0)); b=s>.05; msg=f'{a} cycles {w}-{w+7}: flips {int(b.sum())}'
        if cut: msg+=f' (shell < {cut}: {int(b[...,:cut].sum())}, >= {cut}: {int(b[...,cut:].sum())}); largest |s| {s[...,:cut].max():.3f} | {s[...,cut:].max():.3f}; largest step {st[...,:cut].max():.3f} | {st[...,cut:].max():.3f}'
        else: msg+=f'; largest |s| {s.max():.3f}; largest step {st.max():.3f}; steps > 5 % {int((st>.05).sum())}'
        print(msg)
        if w in J:
            c=sorted(map(tuple,np.argwhere(b)),key=lambda q:-s[q]); open(f'flips_{sys.argv[1]}_{a}_{w}.txt','w').write('# k j i |s| largest step chi dr at the start, shell\n'+''.join('%d %d %d %.3f %.3f %.3g\n'%(*q,s[q],st[q],t0[q]) for q in c)); print('     ',' '.join('%s:%.2f'%(tuple(int(v) for v in q),s[q]) for q in c[:24]))
    hp=dumps(D,'hydro_w',c0); vp=dumps(D,'vet',c0)
    if end in hp and end in vp:
        h,_,_,chi,t=depth(hp[end]); x=vett.read_bin(vp[end]); r=.5*(rf[1:]+rf[:-1]); g=float(deck['problem']['star_gm'])/r**2; c=float(deck['rad_vet']['c_light']); tau=np.cumsum((chi.mean((0,1))*np.diff(rf))[::-1])[::-1]; Ee=x['vet_e'].astype(float); fr=(chi*(x['vet_f1']-4/3*Ee*h['velx'])/c).mean((0,1))/h['dens'].astype(float).mean((0,1))/g; v=np.diff(rf**3)/3; z=(tau>.3)&(tau<30); ke=((.5*h['dens'].astype(float)*(h['vely'].astype(float)**2+h['velz'].astype(float)**2)).mean((0,1))*v)[z].sum(); M[a]=(tau,Ee.mean((0,1)),fr,ke)
if len(M)==2:
    t,e,f,k=M['sw2']; _,e2,f2,k2=M['fsd2']; s=np.where((t>.01)&(t<30))[0]; i=s[np.abs(e2/e-1)[s].argmax()]; j=s[np.abs(f2-f)[s].argmax()]; print(f'end, tau .01-30: shell mean E, largest change {100*(e2[i]/e[i]-1):+.3f} % at shell {i} tau {t[i]:.2g}; push/g largest change {f2[j]-f[j]:+.4f} ({f[j]:.3f} to {f2[j]:.3f}) at shell {j} tau {t[j]:.2g}; lateral KE tau .3-30 {100*(k2/k-1):+.3f} %')
