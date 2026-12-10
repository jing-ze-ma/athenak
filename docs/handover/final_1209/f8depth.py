#!/usr/bin/env python3
"""f8depth.py <the arguments of f8size.py> : at the C1 probe's cells (tc1.py, c74: opaque t > 3 beside thin t < .3 outside,
w > 0 at the face, thin |H'|/J < .3) the cell depth t, the estimate of the miss and the size of the candidate. Reads only.
Needs f8size.py and lat_chi.py beside it, and a vet dump with vet_c1, vet_jr, vet_kpc, vet_w1p, vet_g1-3, vet_u1-3.
  measured  1 - F/Phi (comoving), sums weighted by the force
  estimate  x/2/(1 + x), x = .75 w t/2: w the code's face weight, t the opaque cell's depth
  s         t/(t_in + t), t_in the depth of the next cell inwards;  S = eps B + (1 - eps) J
  factor    1 - s (S_in/S - 1), held in [0, 1]: the source at the face over the source at the centre"""
import contextlib, io, os, sys
import numpy as np
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
with contextlib.redirect_stdout(io.StringIO()) as o:
    exec(compile(open(os.path.join(here, 'f8size.py')).read(), 'f8size', 'exec'))
print(o.getvalue().split('\n')[0])
need = ['vet_jr', 'vet_kpc', 'vet_w1p'] + ['vet_%s%d' % (a_, k) for a_ in 'gu' for k in (1, 2, 3)]
if [k for k in need if k not in v]: sys.exit('FATAL: not in the vet dump: ' + ' '.join(k for k in need if k not in v))
hj = np.sqrt(sum((G(v, 'vet_g%d' % k) - G(v, 'vet_u%d' % k))**2 for k in (1, 2, 3)))
J = G(v, 'vet_jr'); ep = np.minimum(G(v, 'vet_kpc'), 1.); w1 = G(v, 'vet_w1p')
S = ep*float(rv['arad'])*(gm1*G(h, 'eint')/d)**4 + (1 - ep)*J
face = np.zeros(d.shape, bool)
face[..., 1:-1] = ((t[..., :-1] > 3) & (t[..., 1:] < .3) & (w1[..., :-1] > 0) & (hj[..., 1:] < .3))[..., 1:]
In = lambda z: np.concatenate([z[..., :1], z[..., :-1]], -1)      # the next cell inwards
x = .75*w1*t/2; est = x/2/(1 + x); s = t/(In(t) + t); raw = 1 - s*(In(S)/S - 1); fac = np.clip(raw, 0, 1)
q = lambda z: '%.3g (%.3g - %.3g)' % tuple(np.percentile(z, (50, 16, 84)))
def show(n, m):
    if not m.any(): print('%-22s cells 0' % n); return
    f = force[m]; a_, b = miss[m]/f, est[m]
    print('%-22s cells %5d  miss measured %+6.1f %%  estimate %+6.1f %%  | per cell: measured %s  estimate %s  correlation %s' % (
          n, m.sum(), 100*miss[m].sum()/f.sum(), 100*(b*f).sum()/f.sum(), q(a_), q(b), '%.2f' % np.corrcoef(a_, b)[0, 1] if m.sum() > 2 else '-'))
    print('%22s t %s  w %s  s %s  eps %s  S_in/S %s  factor %s  held at 0: %.1f %%, at 1: %.1f %%' % ('', q(t[m]), q(w1[m]), q(s[m]),
          q(ep[m]), q((In(S)/S)[m]), q(fac[m]), 100*(raw[m] < 0).mean(), 100*(raw[m] > 1).mean()))
print('median (16 - 84 %)')
for lo, hi in ((30, 1e3), (.01, 30)):
    m = face & (T > lo) & (T <= hi); print('== own depth %g - %g' % (lo, hi)); show('all', m)
    for p0, p1 in ((3, 10), (10, 30), (30, 100), (100, 1e9)): show('  t %g - %g' % (p0, p1), m & (t > p0) & (t <= p1))
    for p0, p1 in ((0, .05), (.05, .3), (.3, 1.01)): show('  w %g - %g' % (p0, p1), m & (w1 > p0) & (w1 <= p1))
