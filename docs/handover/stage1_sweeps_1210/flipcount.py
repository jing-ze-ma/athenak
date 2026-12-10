# flipcount.py TABLE VETT_DIR RUN1 RUN2 [RUN3] (lat_chi.py beside it or in PYTHONPATH): flipping cells of runs of 24 cycles
# from one restart, vet_e every cycle, hydro_w + vet at the last one.  c81's count (t99.py): s = mean over 8 cycles of
# (-1)^n ln(E_n/E_(n-1)), less its shell median; a cell flips if |s| > .05.  Windows: cycles 5-12 (as c81), 17-24 (judged).
import argparse, contextlib, glob, io, os, re, sys
import numpy as np
table, vdir, runs = sys.argv[1], sys.argv[2], sys.argv[3:]
sys.path[:0] = [vdir, os.path.dirname(os.path.abspath(__file__))]
import vett, lat_chi as L


def cyc(f):
    return int(re.search(rb'cycle=\s*(\d+)', open(f, 'rb').read(4096))[1])


def dumps(d, v):
    return {cyc(f): f for f in sorted(glob.glob('%s/bin/*.%s.*.bin' % (d, v)))}


first, light = None, None
for d in runs:
    fe = {**dumps(d, 'vet'), **dumps(d, 'vet_e')}
    fh, fv = dumps(d, 'hydro_w'), dumps(d, 'vet')
    c0 = max(fe) - 24
    miss = [n for n in range(4, 25) if c0 + n not in fe]
    if miss or c0 + 24 not in fh or c0 + 24 not in fv:
        sys.exit('%s: no vet_e at cycles %s, or no hydro_w + vet at the last one' % (d, miss))
    print('==', d, 'restart cycle', c0)
    s, ch, e0 = [0.0, 0.0], 0.0, vett.read_bin(fe[c0 + 4])['vet_e'].astype(float)
    for n in range(5, 25):
        e = vett.read_bin(fe[c0 + n])['vet_e'].astype(float)
        y, e0 = np.log(e/e0), e
        for w, a in enumerate((5, 17)):
            if a <= n < a + 8:
                s[w] = s[w] + (-1)**n*y/8
        if n >= 17:
            ch = np.maximum(ch, np.abs(y))
    s = [np.abs(q - np.median(q.reshape(-1, q.shape[-1]), 0)) for q in s]
    with contextlib.redirect_stdout(io.StringIO()):
        h, deck, tab, rf, _, tu, du, ku, gm1 = L.load(argparse.Namespace(
            dump=fh[c0 + 24], vett=vdir, grid=None, table=table))
    v, me = vett.read_bin(fv[c0 + 24]), deck['mesh']
    G = lambda x, k: x[k].astype(float)
    rho = G(h, 'dens')
    kap = ku*L.kappa(tab, gm1*G(h, 'eint')/rho*tu, rho*du)
    n3, n2, n1 = rho.shape
    r, x2 = 0.5*(rf[1:] + rf[:-1]), (float(me['x2min']), float(me['x2max']))
    th, dth = x2[0] + (np.arange(n2) + 0.5)*(x2[1] - x2[0])/n2, (x2[1] - x2[0])/n2
    dph = (float(me['x3max']) - float(me['x3min']))/n3
    chi = rho*kap
    t = [chi*np.diff(rf), chi*r*dth, chi*r*np.sin(th)[None, :, None]*dph]   # cell depths r, theta, phi
    tau = np.cumsum(t[0][..., ::-1], -1)[..., ::-1]
    thin = np.zeros(rho.shape, np.int8)
    out = np.zeros(rho.shape, bool)
    out[..., :-1] = t[0][..., 1:] < 0.3
    thin[..., :-1] += out[..., :-1]
    thin[..., 1:] += t[0][..., :-1] < 0.3
    for q, ax in ((t[1], 1), (t[2], 0)):
        for k in (1, -1):
            thin += np.roll(q, k, ax) < 0.3   # (periodic theta and phi)
    c = float((deck.get('rad_vet') or deck['rad_m1']).get('c_light', 2.99792458e10))
    g = float(deck['problem']['star_gm'])/r**2
    F, P = [G(v, k) - 4.0/3.0*G(h, 'velx')*e0 for k in ('vet_f1', 'vet_phi1')]
    for w, nm in enumerate(('cycles  5-12', 'cycles 17-24')):
        a = s[w]
        m = a > 0.05
        i = np.nonzero(m.any((0, 1)))[0]
        print('%s: |s| > .05: %d cells (shell < 160: %d, >= 160: %d), > .2: %d, > .01: %d, largest %.3f; deepest-set '
              'flipping shell %s' % (nm, m.sum(), m[..., :160].sum(), m[..., 160:].sum(), (a > 0.2).sum(),
                                     (a > 0.01).sum(), a.max(), i[0] if len(i) else '-'))
        for lo, hi in ((0, 1), (1, 10), (10, 30), (30, 100), (100, 300), (300, 1e99)):
            print('   depth chi dr %g - %g: %d' % (lo, hi, (m & (t[0] >= lo) & (t[0] < hi)).sum()))
    m = s[1] > 0.05
    nm = 'flipcells_%s.txt' % os.path.basename(os.path.normpath(d))
    with open(nm, 'w') as fo:
        fo.write('# k j i  |s|  largest |ln E_n/E_(n-1)|, cycles 17-24  chi dr  tau  thin faces (of 6)  outer face thin\n')
        for p in np.argwhere(m)[np.argsort(-s[1][m])]:
            p = tuple(p)
            fo.write('%d %d %d %.3f %.3f %.3g %.3g %d %d\n' % (*p, s[1][p], ch[p], t[0][p], tau[p], thin[p], out[p]))
    print('   every flipping cell of cycles 17-24:', nm)
    if first is None:
        first = m
    q = [e0, kap*F/c/g, kap*P/c/g]
    if light is None:
        light = [x[first] for x in q]
        mean1 = e0.mean((0, 1))
        print('   at the %d cells: force/g median %.3f, by the face flux Phi %.3f' % (
              first.sum(), np.median(light[1]), np.median(light[2])) if first.any() else '   no flipping cell')
    else:
        if first.any():
            x = [z[first] for z in q]
            p = np.percentile(x[0]/light[0], (16, 50, 84))
            print('   at run 1\'s %d cells: E/E(run 1) %.3f (%.3f - %.3f); force/g median %.3f | run 1 %.3f; by Phi %.3f | '
                  '%.3f' % (first.sum(), p[1], p[0], p[2], np.median(x[1]), np.median(light[1]), np.median(x[2]),
                            np.median(light[2])))
        z = np.abs(e0.mean((0, 1))/mean1 - 1)
        print('   shell mean E against run 1: largest change %.1e (shell %d), median %.1e' % (z.max(), z.argmax(),
                                                                                           np.median(z)))
    sys.stdout.flush()
