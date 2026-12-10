#!/usr/bin/env python3
"""F15: size of HrCellFlux's ring term (the thin share's L_z given back to F_phi of the
ring) from the ordinary dumps, per shell (TGREVIEW).  Reads only; lat_chi.py beside it.

  python3 ring_force.py RUN.hydro_w.N.bin RUN.vet.M.bin --vett DIR [--table F] [--grid F]
      [--h H]

The ring term is dF = -w R d, one d per ring (r, theta).  Dumps don't hold it; ESTIMATE:
d from the w-weighted fit of F_phi - Phi_phi (cell flux less the mean of its faces' energy
flux) to w R on each ring, w = the closure's ramp of |F'|/(c E) (not the code's w).
Control: the same fit of F_theta - Phi_theta along theta lines, which have no such term.
force: rms over the shell of chi |w R d|/(rho c), in % of g; phi, theta (control), and
the total lateral forces chi F'_phi, chi F'_theta, same units.
mean F, v: rms over the rings of the ring-mean F'_phi (v_phi) over the rms over the theta
lines of the line-mean F'_theta (v_theta); alike (1) without a false torque.
With --h H and a PF_PROBE vet dump: the term itself, EXACT: F_phi of the dump less
HrCellFlux's row (lat_probe.py's), theta the same (control, ~0); w the code's; cells cut
by flux_cone (|F| > 0.999 c E) left out of it, counted (cut).
H: the last 'HRFLUX thin share ... (h H)' of the log.
RULE (posted before the numbers): harmless if force < 0.5 % and v ratio < 1.5 at every
tau > 0.01.
"""
import argparse
import sys

import numpy as np

import lat_chi as lc
from lat_probe import row


def rms(q):
    return np.sqrt(np.mean(q*q))


def fit(y, w, ax):   # y ~ w d, one d per line along ax
    return w*(w*y).sum(ax, keepdims=True)/np.maximum((w*w).sum(ax, keepdims=True), 1e-30)


ap = argparse.ArgumentParser(description=__doc__,
                             formatter_class=argparse.RawDescriptionHelpFormatter)
for a in ('dump', 'vet', '--vett', '--table', '--grid', '--h'):
    ap.add_argument(a, **({'required': True} if a == '--vett' else {}))
a = ap.parse_args()
h, deck, tab, rf, f, tu, du, ku, gm1 = lc.load(a)
import vett  # noqa: E402
x = vett.read_bin(a.vet)
if (a.h is None) != ('vet_w1m' not in x):
    sys.exit('FATAL: --h goes with a PF_PROBE vet dump, and only with it')
if x['cycle'] != h['cycle']:
    sys.exit('FATAL: cycles %d and %d' % (h['cycle'], x['cycle']))
rv = deck.get('rad_vet') or deck['rad_m1']
c = float(rv['c_light'])
c0, c1 = float(rv.get('closure_w_c0', .3)), float(rv.get('closure_w_c1', .6))
df = float((deck.get('hydro') or deck['mhd'])['dfloor'])
gm = float(deck['problem']['star_gm'])
np.seterr(divide='ignore', invalid='ignore')
r, n1 = .5*(rf[1:] + rf[:-1]), len(rf) - 1
out, cm = [], np.zeros(n1)
for i in range(n1):
    s = np.s_[::f[i], ::f[i], i]
    d = h['dens'][s].astype(float)
    k = ku*lc.kappa(tab, gm1*h['eint'][s]/d*tu, d*du)
    cm[i] = (d*k).mean()
    e = x['vet_e'][s].astype(float)
    v = [h[q][s].astype(float) for q in ('velx', 'vely', 'velz')]
    fc = [x['vet_f%d' % q][s] - 4/3*v[q - 1]*e for q in (1, 2, 3)]
    t = np.clip((np.sqrt(sum(q*q for q in fc))/(c*e) - c0)/(c1 - c0), 0, 1)
    w = t*t*(3 - 2*t)
    u = k/c*r[i]**2/gm*100
    y = [x['vet_f%d' % q][s].astype(float) - x['vet_phi%d' % q][s] for q in (2, 3)]
    # arrays [phi, theta]: rings along axis 0, theta lines along axis 1
    cut, rp, rt = 0, fit(y[1], w, 0), fit(y[0], w, 1)
    est = rms(u*rp)
    if a.h:
        p = {q[4:]: x[q][s].astype(float) for q in x if q.startswith('vet_')}
        w, b = .5*(p['w1m'] + p['w1p']), 1/(c*c*float(a.h))
        ok = np.sqrt(p['f1']**2 + p['f2']**2 + p['f3']**2) < .999*c*e
        cut = (~ok).sum()
        rt, rp = [ok*(p['f' + n] - row(w, rf[i+1] - rf[i], (
            p['s' + n], p['dv' + n], c*p['es']*p['g' + n], p['chi']), c, b)) for n in '23']
    z = rms(rp - fit(rp, w*(ok if a.h else 1), 0))/max(rms(rp), 1e-300)
    up = d > 2*df   # (gas above the floor: DflMomentum damps v_theta, not v_phi, at it)
    m = [rms((up*v[q]).sum(b)/np.maximum(up.sum(b), 1)) for q, b in ((2, 0), (1, 1))]
    gp, gt = u*rp, u*rt
    b = np.zeros(d.shape[1], bool)   # (the two theta rows at each wall; est: the fit's)
    b[[0, 1, -2, -1]] = True
    n4 = len(b)//4
    rows = [rms(q[:, j]) for q in (gp, u*fit(y[1], w, 0)) for j in (b, np.s_[n4:-n4])]
    out.append((w.mean(), rms(gp), rms(gt), np.percentile(abs(gp), 99), rms(u*fc[2]),
                rms(u*fc[1]), (u*fc[0]).mean(), rms(rp)/rms(fc[2]), rms(rt)/rms(fc[1]),
                rms(fc[2].mean(0)), rms(fc[1].mean(1)), rms(v[2].mean(0)),
                rms(v[1].mean(1)), rms((d*v[2]).mean(0)/d.mean(0)),
                rms((d*v[1]).mean(1)/d.mean(1)), rms(v[2]), rms(v[1]), d.min(), np.median(d),
                (d <= 1.001*df).mean(), cut, est, z, m[0]/m[1], rms(gp[up]) if up.any() else 0.,
                *rows))
tau = np.cumsum((cm*np.diff(rf))[::-1])[::-1]
print('%s cycle %d time %.6e' % (a.dump, h['cycle'], h['time']))
print('shell tau w | force % of g: ring phi, theta control, phi p99 | lateral phi, theta, radial '
      '| fit/F phi theta | meanF phi/theta | mean v phi, theta, ratio, mass-w ratio | rms v phi, theta | rho min, median, share at '
      'dfloor | cut | force phi by the fit | '
      'misfit to w R d | above 2 dfloor: v ratio, force ring phi | '
      'force ring phi by theta row: 2 + 2 wall rows, middle half; the same by the fit')
print('ring term: %s' % ('EXACT (probe)' if a.h else 'ESTIMATE (fit)'))
bad = [[], []]
for i in np.where((tau > .01) & (tau < 100))[0]:
    o = out[i]
    vr = o[11]/o[12]   # (the plain means, as posted)
    for k, no in enumerate((not o[1] < .5, not vr < 1.5)):
        if no:
            bad[k].append(i)
    print('%4d %8.3g %.3f | %7.3f %7.3f %7.3f | %7.3f %7.3f %7.2f | %.2f %.2f | %.2f | '
          '%.2e %.2e %.2f %.2f | %.2e %.2e | %.1e %.1e %.3f | %d | %.3f | %.1e | %.2f %.3f | %.3f %.3f %.3f %.3f' % ((i, tau[i]) + o[:9] + (
              o[9]/o[10], o[11], o[12], o[11]/o[12], o[13]/o[14], o[15], o[16]) + o[17:]))
for k in (0, 1):
    print('shells over the rule, %s: %d %s' % (('force', 'v')[k], len(bad[k]), bad[k]))
