#!/usr/bin/env python3
"""fexcess.py VETT_DIR VET.bin[,HYDRO.bin] ...   (read only)
Cells with |F| > c E in AthenaK `vet` dumps. VETT_DIR = <athenak>/tests/vet_clean (vett.py).
With the hydro_w dump of the same cycle: mass fraction, floor share, and the excess force
(1 - cE/|F|) rho kappa F/c with kappa = 0.34 against gravity in those cells.
Uniform (non-layered) sp meshes get radii; a layered mesh prints the counts only."""
import sys
import numpy as np
sys.path.insert(0, sys.argv[1])
import vett
def key(f, k, d=None):
    for l in open(f, 'rb').read(80000).decode('latin1').split('\n'):
        if '=' in l and l.split('=')[0].strip() == k:
            return float(l.split('=')[1].split('#')[0])
    return d
for a in sys.argv[2:]:
    v, h = (a.split(',') + [None])[:2]
    d = vett.read_bin(v)
    p, c = ('vet' if 'vet_e' in d else 'm1'), key(v, 'c_light', 2.99792458e10)
    E, F = d[p + '_e'], np.stack([d[p + '_f%d' % n] for n in (1, 2, 3)])
    t = np.sqrt((F**2).sum(0))/(c*E)
    x = t > 1.0
    rm = abs(F[2].mean(0)/(c*E.mean(0)))
    print('%s cycle %s t %.6g cells %d n(|F|>cE) %d n(>2) %d n(>10) %d max %.4g at (k,j,i) %s | max F_r %.3g F_th %.3g F_ph %.3g | ring-mean F_ph max %.3g at i %d'
          % (v.split('/')[-1], d['cycle'], d['time'], t.size, x.sum(), (t > 2).sum(), (t > 10).sum(), t.max(),
             np.unravel_index(t.argmax(), t.shape), *(abs(F/(c*E)).reshape(3, -1).max(1)), rm.max(), rm.argmax() % rm.shape[1]))
    if h is None or not x.any():
        continue
    g = vett.read_bin(h)
    if g['cycle'] != d['cycle']:
        print('   hydro dump is of cycle %s: skipped' % g['cycle'])
        continue
    rho, df = g['dens'], key(v, 'dfloor', 0.0)
    print('   violating cells: rho < 1.01 dfloor %.3f, rho/dfloor median %.3g max %.3g, shells i %d..%d'
          % ((rho[x] < 1.01*df).mean(), np.median(rho[x])/df, rho[x].max()/df, np.where(x.any((0, 1)))[0][0], np.where(x.any((0, 1)))[0][-1]))
    if '_x1f' in d:
        th = np.linspace(key(v, 'x2min'), key(v, 'x2max'), rho.shape[1] + 1)
        m = rho*np.diff(d['_x1f']**3)*(np.cos(th[:-1]) - np.cos(th[1:]))[None, :, None]
        ax = np.where(x, 1 - 1/np.maximum(t, 1), 0)*0.34*np.sqrt((F**2).sum(0))/c
        gr = key(v, 'star_gm')/d['_x1v']**2
        print('   mass fraction %.2e; excess force / gravity in the cells: mass mean %.3g, max %.3g' % (m[x].sum()/m.sum(), (m*ax)[x].sum()/(m*gr)[x].sum(), (ax/gr).max()))
