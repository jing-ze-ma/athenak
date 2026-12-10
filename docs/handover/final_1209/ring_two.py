#!/usr/bin/env python3
"""Two-way forms of ring_stream.py's L_z return, on paper, from one PF_PROBE dump (AVGAUDIT).
Reads only; lat_probe.py and lat_chi.py beside it.

  python3 ring_two.py RUN.hydro_w.N.bin RUN.vet.M.bin --vett DIR --h H

The L_z N that the thin share takes off a ring becomes light of the ring, dF = w R d, that
streams through both x1 faces, up * c outward and dn * c inward:
  d_i (sum (q + chi/c) V w R^2 + up_i + dn_i) - up_(i-1) d_(i-1) - dn_(i+1) d_(i+1) = N_i
Forms up, dn: ring 0, 0; stream 1, 0 (both as ring_stream.py: the control); half 1/2, 1/2;
rays (1 + 3 g)/4, (1 - g)/4 with g = H_r/J of the rays, clipped to 0..1.
Printed per shell: each form's ring-mean force rms over the rings (% of g), all cells' rms
over the lateral force.  RULE (posted before the numbers): ring mean <= 0.1 % of g at every
tau .01-30 and all cells <= 5 % of the lateral force.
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
F = {'ring': lambda g: (0*g, 0*g), 'stream': lambda g: (1 + 0*g, 0*g),
     'half': lambda g: (.5 + 0*g, .5 + 0*g), 'rays': lambda g: ((1 + 3*g)/4, (1 - g)/4)}
N, D, O = [np.zeros((n1, n2)) for _ in range(3)]
U, B, P = {k: 0*N for k in F}, {k: 0*N for k in F}, []
for i in range(n1):
    p = {k[4:]: x[k][..., i].astype(float) for k in x if k.startswith('vet_')}
    rho, vp, w = h['dens'][..., i], h['velz'][..., i], .5*(p['w1m'] + p['w1p'])
    ct = p['chi']/c
    g = q + ct
    f0 = (p['s3'] - p['dv3'])/g
    fr = row(w, dr[i], (p['s3'], p['dv3'], c*p['es']*p['g3'], p['chi']), c, q)
    N[i], D[i] = (-g*(fr - f0)).sum(0)*r[i]*V[i], (g*w).sum(0)*r[i]*V[i]
    # (old light: the part f k0 q (T - F^n) of N, F^n from s3 - chi/c 4/3 v E)
    o = w < 1
    ws = 1/np.where(o, dr[i]*c*(1 - w), 1.)
    f = np.where(o, w*(g + ws)/(g + w*ws), 1.)*np.where(o, ws/(g + ws), 1.)
    O[i] = -(f*(q*c*p['es']*p['g3'] - p['s3'] + ct*4/3*vp*p['es'])).sum(0)*r[i]*V[i]
    gr = np.clip(p['g1'], 0, 1)
    for k in F:
        u, b = F[k](gr)
        U[k][i] = (rf[i+1]**3*p['w1p']*w*u/c).sum(0)
        B[k][i] = (rf[i]**3*p['w1m']*w*b/c).sum(0)*(i > 0)
    u = p['chi']/rho/c*r[i]**2/gm*100
    P.append((w, u, rms(u*(p['f3'] - 4/3*vp*p['es']))))


def solve(k, y):   # (Thomas; rows without a thin share: d = 0)
    m, y = D + U[k] + B[k], y.copy()
    m = np.where(m > 0, m, 1.)
    for i in range(1, n1):
        z = U[k][i-1]/m[i-1]
        m[i] -= z*B[k][i]
        y[i] += z*y[i-1]
    e = y/m
    for i in range(n1 - 2, -1, -1):
        e[i] += B[k][i+1]*e[i+1]/m[i]
    return e


d = {k: solve(k, N) for k in F}
print('%s cycle %d; c h/dr %.3g - %.3g' % (a.vet, x['cycle'], c*float(a.h)/dr.max(),
                                          c*float(a.h)/dr.min()))
print('shell tau w | lateral force %% of g | %s: ring-mean force %% of g, all cells / lateral'
      % ', '.join(F))
W = {k: [] for k in F}
for i in np.where((tau > .01) & (tau < 30))[0]:
    w, u, lat = P[i]
    if w.max() == 0:
        continue
    for k in F:
        z = u*w*d[k][i]
        W[k].append((i, rms(z.mean(0)), rms(z)/lat))
    print('%4d %8.3g %.3f | %.3f | %s' % (i, tau[i], w.mean(), lat, ' | '.join(
        '%.4f %.4f' % W[k][-1][1:] for k in F)))
for k in F:
    z, m = np.array(W[k]), abs(N).sum()
    top = U[k][-1]*d[k][-1]
    ck = abs((N - D*d[k]).sum(0) - top).max()/m
    print('%-6s ring mean max %.6f %% of g (shell %d), shells > .1: %d of %d | all cells / '
          'lateral max %.4f (shell %d) | leaves at the top |.| %.2e | L_z CHECK %.1e | %s' % (
              k, z[:, 1].max(), z[z[:, 1].argmax(), 0], (z[:, 1] > .1).sum(), len(z),
              z[:, 2].max(), z[z[:, 2].argmax(), 0], abs(top).sum()/m, ck,
              'MET' if z[:, 1].max() <= .1 and z[:, 2].max() <= .05 else 'MISSED'))
# where the L_z is made: |N| of each shell, summed over tau ranges, share of the total
s = abs(N).sum(1)/abs(N).sum()
print('made at tau > 10, 3-10, 1-3, .3-1, .1-.3, < .1: ' + ' '.join('%.3f' % s[
    (tau < b) & (tau >= e)].sum() for b, e in ((1e99, 10), (10, 3), (3, 1), (1, .3), (.3, .1),
                                               (.1, 0))))
# stream's ring-mean force by its source: old light | the rest, and N made at tau > 3, 1-3,
# .1-1, < .1 (the parts add up with signs, their rms do not)
t = tau[:, None]
S = {'old': O, 'rest': N - O, '>3': N*(t >= 3), '1-3': N*((t < 3) & (t >= 1)),
     '.1-1': N*((t < 1) & (t >= .1)), '<.1': N*(t < .1)}
E = {k: solve('stream', y) for k, y in S.items()}
print('SOURCES of stream\'s ring mean, % of g: shell tau all | ' + ' '.join(S))
for i in np.where((tau > .01) & (tau < 30))[0][::2]:
    w, u = P[i][:2]
    print('%4d %8.3g %.4f | %s' % (i, tau[i], rms((u*w).mean(0)*d['stream'][i]), ' '.join(
        '%.4f' % rms((u*w).mean(0)*e[i]) for e in E.values())))
