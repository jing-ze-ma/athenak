# 09hk: opaque minima by > 5 % every 20 cycles to 300, and whether the same cells come and go
import sys,glob,re,argparse,contextlib,io,numpy as np; V='/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'; sys.path[:0]=[V,'.']; import vett,lat_chi as L
cy=lambda p:int(re.search(rb'cycle=\s*(\d+)',open(p,'rb').read(4096))[1])-32253; S='/resnick/scratch/jingze/'; T_='/resnick/groups/carnegie_poc/jingze/fresh_prod_1120/tables/rosseland_mesakap_gs98_x0.70_z0.02.txt'
h0=[p for p in glob.glob(S+'cand4_1209/runs/t9fin6/bin/*.hydro_w.*.bin') if cy(p)==0][0]
with contextlib.redirect_stdout(io.StringIO()): h,deck,tab,rf,_,tu,du,ku,gm1=L.load(argparse.Namespace(dump=h0,vett=V,grid=None,table=T_))
d=h['dens'].astype(float); t0=d*ku*L.kappa(tab,gm1*h['eint']/d*tu,d*du)*np.diff(rf); op=t0>=10; f={cy(p):p for r in('fsd1','fsd1L') for p in glob.glob(f'runs/{r}/bin/*.vet_e.*.bin')}
def ratio(E):
    m=np.full(E.shape,np.inf)
    for ax in(0,1):
        for s in(1,-1): m=np.minimum(m,np.roll(E,s,ax))
    m[...,1:]=np.minimum(m[...,1:],E[...,:-1]); m[...,:-1]=np.minimum(m[...,:-1],E[...,1:]); q=E/m; q[...,[0,-1]]=9; return q
C={}; Q={}
for n in range(20,301,20):
    q=ratio(vett.read_bin(f[n])['vet_e'].astype(float)); C[n]=[tuple(int(v) for v in c) for c in np.argwhere(op&(q<.95))]; Q[n]=q; print(f'cycle {n}: by > 5 % {len(C[n])}, by > 2x {int((op&(q<.5)).sum())}:',' '.join(f'{c}:{q[c]:.2f}' for c in sorted(C[n],key=lambda c:q[c])),flush=True)
A=sorted({c for v in C.values() for c in v}); print(len(A),'cells in all; E / lowest neighbour at cycles',list(Q))
for c in A: print('  ',c,'chi dr %.0f'%t0[c],' '.join('%.2f%s'%(min(Q[n][c],9),'*' if c in C[n] else '') for n in Q),'| listed',sum(c in C[n] for n in C),'times')
