#!/usr/bin/env python3
# coldgas.py TABLE VETT_DIR DUMP.hydro_w.NNNNN.bin ...   (lat_chi.py beside it; reads only; CPU, not on a login node)
# How dark is the thin gas beside opaque cells?  Faces (r, theta, phi) between a cell with chi dr >= 10 and one with < 3:
# S/E of the thin cell, weighted with the light leaving the opaque cell, S/(1 + 0.75 chi dr) x r^2 (SCCONS's cold2.py; lateral
# faces with the same weight).  S = (ks E + ka a T^4)/chi, ks = min(0.34 cm2/g, 0.999 kappa), as the rays' source.
# GRID=FILE: the run's *.x1grid.txt, if it is not in the run directory.  E is the dump's vet_e (or m1_e) of the same cycle.  Rule (SCCONS): the ramp is unusable if more than 5 % of that light
# leaves into gas with S/E < .5.  By its column, the ramp keeps the light within 10 % only for S/E >= .91.
import argparse, contextlib, glob, io, os, re, sys
import numpy as np
sys.path[:0] = [sys.argv[2], os.path.dirname(os.path.abspath(__file__))]
import vett, lat_chi as L


def cyc(f):
    return int(re.search(rb'cycle=\s*(\d+)', open(f, 'rb').read(4096))[1])


for f in sys.argv[3:]:
    print('==', f, 'cycle', cyc(f))
    d, b = os.path.split(f)
    m = [g for v in ('vet', 'm1') for g in sorted(glob.glob(os.path.join(d, b.split('.hydro_w.')[0] + '.%s.*.bin' % v)))
         if cyc(g) == cyc(f)]
    if not m:
        print('   SKIPPED: no vet dump of this cycle')
        continue
    with contextlib.redirect_stdout(io.StringIO()):
        h, deck, tab, rf, _, tu, du, ku, gm1 = L.load(argparse.Namespace(dump=f, vett=sys.argv[2], grid=os.environ.get('GRID'),
                                                                        table=sys.argv[1]))
    v = vett.read_bin(m[0])
    E = v['vet_e' if 'vet_e' in v else 'm1_e'].astype(float)
    rho = h['dens'].astype(float)
    T = gm1*h['eint']/rho                                        # (code units: a T^4 with the deck's arad)
    k = L.kappa(tab, T*tu, rho*du)
    t = rho*ku*k*np.diff(rf)
    B = float((deck.get('rad_vet') or deck['rad_m1'])['arad'])*T**4
    es = np.minimum(0.34/k, 0.999)
    q = es + (1 - es)*B/E
    W = q*E/(1 + 0.75*t)*rf[1:]*rf[:-1]
    print('   check: a T^4/E in cells deeper than 10: median %.4f (must be 1)' % np.median((B/E)[t > 10]))
    for name, ax in (('outward', [(2, 1)]), ('all others', [(2, -1), (0, 1), (0, -1), (1, 1), (1, -1)])):
        w, s, a = [], [], []
        for x, n in ax:
            ok = (t >= 10) & (np.roll(t, -n, x) < 3)
            e = [slice(None)]*3
            e[x] = -1 if n == 1 else 0                           # (no faces across the mesh's edges)
            ok[tuple(e)] = False
            w.append(W[ok])
            s.append(np.roll(q, -n, x)[ok])
            a.append(np.roll(B/E, -n, x)[ok])
        w, s, a = map(np.concatenate, (w, s, a))
        if not len(w):
            print('   %-10s no opaque | thin faces: nothing said' % name)
            continue
        print('   %-10s %7d faces | S/E lowest %.3f median %.3f | a T^4/E lowest %.3f | share of the light into S/E <'
              ' .5: %.1e, .8: %.1e, .91: %.1e, .95: %.1e' % (name, len(w), s.min(), np.median(s), a.min(),
              *[w[s < c].sum()/w.sum() for c in (.5, .8, .91, .95)]))
    print('   all cells thinner than 3: S/E 1 %%, 50 %%: %.4f %.4f' % tuple(np.percentile(q[t < 3], (1, 50))))
