#!/usr/bin/env python3
"""The push of the thin share's L_z return, from the code's own ring term (PF_PROBE's vet_ring).

  python3 rpush.py RUNDIR/bin --vett DIR        (lat_chi.py, ring_flux.py beside it; reads only)

Every cycle with a hydro_w and a vet dump, shells of tau .01-30 (star: only its opaque cells
have a ring term; its turn of the whole gas is not in here).  ring-mean: rms over the rings of
the ring's mean push, % of g.  all/lateral: rms of all cells' push over that of the lateral
force.  With the vet dumps of the cycles before and after: a second line without the cells whose E
jumped for one cycle and their 26 neighbours (ring_flux.py's mask, --jump).  RULE: ring-mean <= .1 % of g and all/lateral <= .05 in every shell."""
import argparse
import glob
import sys

import numpy as np

import lat_chi as lc
from ring_flux import jumped

ap = argparse.ArgumentParser(description=__doc__,
                             formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument('bin')
ap.add_argument('--vett', required=True)
ap.add_argument('--jump', type=float, default=.01)
a = ap.parse_args()
sys.path.insert(0, a.vett)
import vett  # noqa: E402


def mean(q, ok, ax):
    return (q*ok).sum(ax)/np.maximum(ok.sum(ax), 1)


def dumps(v):
    return {vett.read_bin(f)['cycle']: f for f in sorted(glob.glob('%s/*.%s.*.bin' % (a.bin, v)))}


H, X = dumps('hydro_w'), dumps('vet')
for n in sorted(set(H) & set(X)):
    D, h, x = lc.header_deck(H[n], vett), vett.read_bin(H[n]), vett.read_bin(X[n])
    if 'vet_ring' not in x:
        sys.exit('FATAL: no vet_ring: run with PF_PROBE=1')
    if any(p['f'] != 1 for p in x.get('_rows', [])):
        sys.exit('FATAL: a mesh with layers')
    c, gm = float(D['rad_vet']['c_light']), float(D['problem']['star_gm'])
    rf = np.array(x['_x1f'], float)
    dr, r = np.diff(rf), .75*np.diff(rf**4)/np.diff(rf**3)
    tau = np.cumsum((x['vet_chi'].mean((0, 1))*dr)[::-1])[::-1]
    u = x['vet_chi']/h['dens']/c*r**2/gm*100
    z = u*x['vet_ring']
    l2, per = u*(x['vet_f3'] - 4/3*h['velz']*x['vet_es']), D['mesh']['ix2_bc'] == 'periodic'
    near = [np.log(vett.read_bin(X[k])['vet_e'].astype(float)) for k in (n-1, n+1) if k in X]
    for nm in ('all cells',) + (('no jumps',) if near else ()):
        ok = np.ones(z.shape)
        if nm == 'no jumps':
            ok -= jumped(x['vet_e'].astype(float), [np.exp(y) for y in near], a.jump, per)[0]
        lat, al = [np.sqrt(mean(y*y, ok, (0, 1))) for y in (l2, z)]
        m = np.sqrt((mean(z, ok, 0)**2).mean(0))
        s = np.where((tau > .01) & (tau < 30) & (al > 0))[0]
        if not len(s):
            print('cycle %d, %s: no ring term at tau .01-30' % (n, nm))
            continue
        q = al[s]/lat[s]
        i, j = m[s].argmax(), q.argmax()
        print('cycle %d, %s (left out %.1e, %d neighbour cycles): ring-mean max %.4f %% of g (shell '
              '%d, tau %.3g), %d of %d shells > .1 | all/lateral max %.4f (shell %d, tau %.3g), %d '
              'shells > .05' % (n, nm, 1 - ok.mean(), len(near), m[s][i], s[i], tau[s[i]], (
                  m[s] > .1).sum(), len(s), q[j], s[j], tau[s[j]], (q > .05).sum()))
        for y, k in enumerate(s):
            if m[k] > .1 or q[y] > .05 or n == max(set(H) & set(X)):
                print('  %4d tau %8.3g  ring-mean %.4f  all %.4f %% of g  all/lateral %.4f' % (
                    k, tau[k], m[k], al[k], q[y]))
