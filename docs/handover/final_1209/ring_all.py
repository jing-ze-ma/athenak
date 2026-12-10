#!/usr/bin/env python3
"""F15: what lz_return = star with its guard (cells of chi_T dx1 > 1 keep the ring return)
would leave of the ring term, rebuilt from ONE PF_PROBE dump, per shell (TGREVIEW).

  python3 ring_all.py RUN.hydro_w.N.bin RUN.vet.M.bin --vett DIR --h H [--star]

Reads only; lat_chi.py and lat_probe.py beside it.  H: as ring_force.py.  Force of the ring
term, chi dF/(rho c), rms over the shell in % of g: ring (all cells, today) | guard (only
the cells of chi_T dx1 > 1 give and take) | p99 of guard | 2 + 2 theta wall rows, middle
half of guard.  share: cells of chi_T dx1 > 1 with w > 0, % of the shell.
check: the form the dump was made with (today; --star: guard) against the dumped F_phi, rms
over rms F_phi, flux_cone's cells left out (must be < 1e-6).
all (ADVREVIEW): the cells of chi_T dx1 > 1 give as in guard, but ALL of them in the ring take,
weight 1 in place of w (w = 0 too): the smallest return with the same L_z.  L_z: its ring sum,
must be < 1e-12.  --depth X: in place of 1 (only to try the script on stars without such cells).
It is ONE step's return on the state of a run with today's return, not a run with the key.
"""
import argparse
import sys

import numpy as np

import lat_chi as lc
from lat_probe import row


def rms(q):
    return np.sqrt(np.mean(q*q)) if q.size else 0.


ap = argparse.ArgumentParser(description=__doc__,
                             formatter_class=argparse.RawDescriptionHelpFormatter)
for a in ('dump', 'vet', '--vett', '--h'):
    ap.add_argument(a, **({'required': True} if a[0] == '-' else {}))
ap.add_argument('--star', action='store_true')
ap.add_argument('--depth', type=float, default=1.)
a = ap.parse_args()
sys.path.insert(0, a.vett)
import vett  # noqa: E402
deck, h, x = lc.header_deck(a.dump, vett), vett.read_bin(a.dump), vett.read_bin(a.vet)
if x['cycle'] != h['cycle']:
    sys.exit('FATAL: cycles %d and %d' % (h['cycle'], x['cycle']))
c, gm = float(deck['rad_vet']['c_light']), float(deck['problem']['star_gm'])
q, rf = 1/(c*c*float(a.h)), np.array(x['_x1f'], float)
r, dr, f = .5*(rf[1:] + rf[:-1]), np.diff(rf), np.ones(len(rf) - 1, int)
for p in x.get('_rows', []):
    f[p['i0']:p['i0'] + p['vet_e'].shape[2]] = p['f']
tau = np.cumsum((x['vet_chi'].mean((0, 1))*dr)[::-1])[::-1]
print('%s cycle %d\nshell tau | force %% of g: ring, guard, guard p99, guard walls, guard '
      'middle | all, all p99 | share %% | check' % (a.vet, x['cycle']))
worst, bad, lz = 0., [[], [], []], 0.
for i in np.where((tau > .01) & (tau < 100))[0]:
    s = np.s_[::f[i], ::f[i], i]
    v = {k[4:]: x[k][s].astype(float) for k in x if k.startswith('vet_')}
    w, u = .5*(v['w1m'] + v['w1p']), v['chi']/h['dens'][s]/c*r[i]**2/gm*100
    p = (v['s3'], v['dv3'], c*v['es']*v['g3'], v['chi'])
    F, g = row(w, dr[i], p, c, q), q + v['chi']/c
    dF = F - row(0*w, dr[i], p, c, q)

    def ring(m, w=w):   # (V and R are constant along a ring)
        d = (m*g*w).sum(0)
        return -m*w*np.where(d > 0, (m*g*dF).sum(0)/np.where(d > 0, d, 1), 0)
    m = (v['chi']*dr[i] > a.depth)
    t = ring(1.*np.ones_like(w)), ring(1.*m), ring(1.*m, np.ones_like(w))
    lz = max(lz, abs((g*(m*dF + t[2])).sum(0)).max()/max((g*m*abs(dF)).sum(0).max(), 1e-300))
    ok = np.sqrt(v['f1']**2 + v['f2']**2 + v['f3']**2) < .999*c*v['e']
    ck = rms((F + t[a.star] - v['f3'])[ok])/rms(v['f3'])
    worst, n4, G = max(worst, ck), w.shape[1]//4, u*t[1]
    for k in (0, 1, 2):
        if not rms(u*t[k]) < .5:
            bad[k].append(int(i))
    print('%4d %8.3g | %7.3f %7.3f %7.3f %7.3f %7.3f | %7.3f %7.3f | %6.2f | %.1e' % (
        i, tau[i], rms(u*t[0]), rms(G), np.percentile(abs(G), 99),
        rms(G[:, [0, 1, -2, -1]]), rms(G[:, n4:-n4]), rms(u*t[2]),
        np.percentile(abs(u*t[2]), 99), 100*(m & (w > 0)).mean(), ck))
print('CHECK %s: worst %.1e (limit 1e-6), L_z %.1e (1e-12)' % (
    'PASS' if worst < 1e-6 and lz < 1e-12 else 'FAIL', worst, lz))
for k in (0, 1, 2):
    print('shells over 0.5 %% of g, %s: %d %s' % (('ring', 'guard', 'all')[k], len(bad[k]), bad[k]))
