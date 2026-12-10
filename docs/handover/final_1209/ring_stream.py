#!/usr/bin/env python3
"""A local form of the thin share's L_z return, on paper, from one PF_PROBE dump (AVGAUDIT).
Reads only; lat_probe.py and lat_chi.py beside it.

  python3 ring_stream.py RUN.hydro_w.N.bin RUN.vet.M.bin --vett DIR --h H

Today the L_z N that the thin share takes off a ring (r, theta) goes back to the ring's own
F_phi (ring) or to all gas (star).  Here it becomes light of the ring, dF = w R d with one d
per ring, that streams outward at c: with L_z flux A_f R_f w_f dF/c at the outer x1 face,
  d (sum (q + chi/c) V w R^2 + out) = N + (what comes from the ring below),
a march outward over the ring sums; the rest leaves at the top.  Forms: ring; stream; guard
(stream, but cells of chi dx1 > 1 keep their own ring return as with star).
Printed per shell, against the F without any return: ring-mean force rms over the rings, all
cells' rms, both in % of g, the latter also over the lateral force; transfers over E.
RULE (posted before the m35mms numbers): GOOD if the ring-mean force is <= 0.1 % of g at
every tau .01-30, USABLE if <= 0.5 %, and all cells <= 5 % of the lateral force.
H: the last 'HRFLUX thin share ... (h H)' of the log.
"""
import argparse
import sys

import numpy as np

import lat_chi as lc
from lat_probe import row


def rms(q):
    return np.sqrt(np.mean(q*q))


ap = argparse.ArgumentParser(description=__doc__,
                             formatter_class=argparse.RawDescriptionHelpFormatter)
for a in ('dump', 'vet', '--vett', '--h'):
    ap.add_argument(a, **({'required': True} if a in ('--vett', '--h') else {}))
a = ap.parse_args()
sys.path.insert(0, a.vett)
import vett  # noqa: E402
deck, h, x = lc.header_deck(a.dump, vett), vett.read_bin(a.dump), vett.read_bin(a.vet)
if x['cycle'] != h['cycle'] or any(p['f'] != 1 for p in x.get('_rows', [])):
    sys.exit('FATAL: the two dumps must be of one cycle, the mesh without layers')
c, gm = float(deck['rad_vet']['c_light']), float(deck['problem']['star_gm'])
q, me = 1/(c*c*float(a.h)), deck['mesh']
rf = np.array(x['_x1f'], float)
dr, V, r = np.diff(rf), np.diff(rf**3)/3, .75*np.diff(rf**4)/np.diff(rf**3)
tau = np.cumsum((x['vet_chi'].mean((0, 1))*dr)[::-1])[::-1]
n3, n2, n1 = h['dens'].shape
F = ('ring', 'stream', 'guard')
L, made, worst, ck = {k: np.zeros(n2) for k in F}, 0., {k: [] for k in F}, 0.
tot = {k: np.zeros(n2) for k in F}
print('%s cycle %d; c h/dr %.3g - %.3g' % (a.vet, x['cycle'], c*float(a.h)/dr.max(),
                                          c*float(a.h)/dr.min()))
print('shell tau w depth, gas drag\'s share of the L_z taken | lateral force %% of g | %s: ring-mean force, all cells, all / lateral '
      '| stream: x1-face transfer / E' % ', '.join(F))
for i in range(n1):
    p = {k[4:]: x[k][..., i].astype(float) for k in x if k.startswith('vet_')}
    rho, vp, w = h['dens'][..., i], h['velz'][..., i], .5*(p['w1m'] + p['w1p'])
    if w.max() == 0 and not any(L[k].any() for k in F):
        continue
    ct = p['chi']/c
    g = q + ct
    f0 = (p['s3'] - p['dv3'])/g
    fr = row(w, dr[i], (p['s3'], p['dv3'], c*p['es']*p['g3'], p['chi']), c, q)
    y, RV = -g*(fr - f0)*r[i]*V[i], r[i]*V[i]
    op = p['chi']*dr[i] > 1
    u, E = p['chi']/rho/c*r[i]**2/gm*100, p['es'].mean(0)
    lat, o = rms(u*(p['f3'] - 4/3*vp*p['es'])), []
    for k in F:
        s = ~op if k == 'guard' else np.ones_like(op)
        out = 0. if k == 'ring' else (rf[i+1]**3*p['w1p']*w*s/c).sum(0)
        D = (g*w*s).sum(0)*RV + out
        d = np.where(D > 0, ((y*s).sum(0) + L[k])/np.where(D > 0, D, 1), 0)
        df = w*s*d
        L[k] = np.where(D > 0, out*d, L[k])
        if k == 'guard':   # (the opaque cells among themselves)
            D = (g*w*op).sum(0)
            df = df + w*op*np.where(D > 0, (y*op).sum(0)/np.where(D > 0, D, 1)/RV, 0)
        tot[k] += ((g*(fr + df - f0))*RV).sum(0)
        z = u*df
        o.append((rms(z.mean(0)), rms(z), rms(z)/lat))
        if .01 < tau[i] < 30:
            worst[k].append((i,) + o[-1])
    made += abs(y.sum(0)).sum()
    if .01 < tau[i] < 30:
        print('%4d %8.3g %.3f %.2g %.3f | %.3f | %s | %.1e' % (i, tau[i], w.mean(), (
            p['chi']*dr[i]).mean(), abs(y*ct/g).sum()/max(abs(y).sum(), 1e-300), lat, ' | '.join('%.4f %.4f %.4f' % s for s in o),
            rms(L['stream']/n3/rf[i+1]**3/E)))
for k in F:
    z, ck = np.array(worst[k]), abs(tot[k] + L[k]).max()/made
    m = z[:, 1].argmax()
    print('%-6s ring-mean force max %.4f %% of g (shell %d), shells > .1: %d, > .5: %d of %d; all '
          '/ lateral max %.4f | leaves at the top, sum over the rings |.| %.2e, net %.2e of what '
          'is made | L_z CHECK %.1e' % (k, z[m, 1], z[m, 0], (z[:, 1] > .1).sum(), (
              z[:, 1] > .5).sum(), len(z), z[:, 3].max(), abs(L[k]).sum()/made,
              L[k].sum()/made, ck))
