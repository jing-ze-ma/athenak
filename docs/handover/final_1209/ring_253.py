#!/usr/bin/env python3
"""Is ring_flux.py's excess of f in phi over theta (shell 253) an error?  (AVGAUDIT)

  python3 ring_253.py BIN_DIR --vett DIR [--last N] [--table F] [--grid F] [--shells A:B]

Reads only; ring_flux.py and lat_chi.py beside it; the same dumps and f as ring_flux.py:
f = sum(chi (F - Phi)/c)/sum(rho) over a phi ring (phi) or theta line (theta), % of g.
Per shell: f of every dump, phi / theta; then Q(phi)/Q(theta)
  all       ring_flux.py's own ratio (the control: the same numbers)
  less one  the smallest ratio when one dump is left out, and that dump's number
  less 1 %  without the 1 % rings and the 1 % lines of largest |f| in each dump
  opaque    only cells of chi dx1 > 1 (with lz_return = star these, and only in phi, still
            get their ring's L_z back), divided by the whole ring's mass;  thin: the others
RULE (posted before the numbers), shell 253: REAL if 'less one' and 'less 1 %' both stay
> 1.5;  FEW EVENTS if either is <= 1.25;  else open.  If 'opaque' is > 1.5 and 'thin' <=
1.25 the excess belongs to the opaque cells, where the ring return acts.
"""
import argparse
import glob
import os
import sys

import numpy as np

import lat_chi as lc
from ring_flux import cycle, rms

ap = argparse.ArgumentParser(description=__doc__,
                             formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument('bin')
ap.add_argument('--vett', required=True)
ap.add_argument('--last', type=int, default=9)
ap.add_argument('--table')
ap.add_argument('--grid')
ap.add_argument('--shells', default='250:258')
a = ap.parse_args()
sys.path.insert(0, a.vett)
import vett  # noqa: E402
H, X = [sorted(glob.glob(os.path.join(a.bin, '*.%s.[0-9]*.bin' % k)))[-a.last:]
        for k in ('hydro_w', 'vet')]
if len(H) != len(X) or not H:
    sys.exit('FATAL: %d hydro_w, %d vet dumps' % (len(H), len(X)))
sh, R = range(*map(int, a.shells.split(':'))), []   # R: dump, shell, phi | theta, kind
for ph, px in {cycle(p): (p, q) for p, q in zip(H, X)}.values():
    a.dump = ph
    h, deck, tab, rf, fac, tu, du, ku, gm1 = lc.load(a)
    x = vett.read_bin(px)
    if x['cycle'] != h['cycle']:
        sys.exit('FATAL: cycles differ: %s %s' % (ph, px))
    c = float((deck.get('rad_vet') or deck['rad_m1'])['c_light'])
    gm, R1 = float(deck['problem']['star_gm']), []
    for i in sh:
        s = np.s_[::fac[i], ::fac[i], i]
        d, r = h['dens'][s].astype(float), .5*(rf[i] + rf[i+1])
        chi = d*ku*lc.kappa(tab, gm1*h['eint'][s]/d*tu, d*du)
        op, o = chi*(rf[i+1] - rf[i]) > 1, []
        for n, ax in ((3, 0), (2, 1)):
            y = chi*(x['vet_f%d' % n][s].astype(float) - x['vet_phi%d' % n][s])/c*r*r/gm*100
            f = [(y*z).sum(ax)/d.sum(ax) for z in (1, op, ~op)]
            g = np.sort(abs(f[0]))
            o.append([rms(f[0]), rms(g[:len(g) - max(len(g)//100, 1)]), rms(f[1]),
                      rms(f[2]), op.mean()])
        R1.append(o)
    R.append(R1)
R = np.array(R)


def ratio(k, i, keep=slice(None)):
    q = np.sqrt((R[keep, i, :, k]**2).mean(0))
    return q[0]/max(q[1], 1e-300)


print('%d dumps of %s' % (len(R), a.bin))
for m, i in enumerate(sh):
    one = [ratio(0, m, np.arange(len(R)) != n) for n in range(len(R))] if len(R) > 1 else [0.]
    lo, t1 = min(one), ratio(1, m)
    print('%4d f phi/theta: %s\n     opaque cells %.3f | Q phi/theta: all %.2f  less one %.2f '
          '(dump %d)  less 1 %% %.2f  opaque %.2f  thin %.2f | %s' % (
              i, ' '.join('%.3f/%.3f' % tuple(q) for q in R[:, m, :, 0]), R[:, m, 0, 4].mean(),
              ratio(0, m), lo, int(np.argmin(one)), t1, ratio(2, m), ratio(3, m),
              'REAL' if min(lo, t1) > 1.5 else 'FEW EVENTS' if min(lo, t1) <= 1.25 else 'open'))
