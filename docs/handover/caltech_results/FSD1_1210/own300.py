import sys,glob,re,argparse,contextlib,io,numpy as np; V='/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'; sys.path[:0]=[V,'.']; import vett,lat_chi as L
src=open('min300.py').read(); i=src.index('C={}; Q={}'); exec(src[:i]); D=sys.argv[1:]; H={cy(p):p for r in D for p in glob.glob(f'runs/{r}/bin/*.hydro_w.*.bin')}; f={cy(p):p for r in D for p in glob.glob(f'runs/{r}/bin/*.vet_e.*.bin')}
for n in sorted(H):
    if n not in f: continue
    with contextlib.redirect_stdout(io.StringIO()): h,_,tab,rf,_,tu,du,ku,gm1=L.load(argparse.Namespace(dump=H[n],vett=V,grid=None,table=T_))
    d1=h['dens'].astype(float); t=d1*ku*L.kappa(tab,gm1*h['eint']/d1*tu,d1*du)*np.diff(rf); q=ratio(vett.read_bin(f[n])['vet_e'].astype(float)); o1=t>=10
    print(D,f'cycle {n}: opaque list of cycle 0: minima by > 5 % {int((op&(q<.95)).sum())}, > 2x {int((op&(q<.5)).sum())} | opaque NOW: {int((o1&(q<.95)).sum())}, > 2x {int((o1&(q<.5)).sum())}, > 10 % {int((o1&(q<.9)).sum())} | opaque at 0 but not now {int((op&~o1).sum())}, now but not at 0 {int((o1&~op).sum())}'); print('    list of 0:',' '.join('%s q %.2f chi dr %.3g now %.3g'%(tuple(int(v) for v in c),q[tuple(c)],t0[tuple(c)],t[tuple(c)]) for c in np.argwhere(op&(q<.95)))); print('    opaque now:',' '.join('%s q %.2f chi dr %.3g'%(tuple(int(v) for v in c),q[tuple(c)],t[tuple(c)]) for c in np.argwhere(o1&(q<.95))[:30]))
