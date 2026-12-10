#!/usr/bin/env python3
"""f8an.py: arguments of f8size.py, --tensor needed. Needs f8size.py, lat_chi.py beside it. Reads only.
Opaque 3|0.3 cliff cells: how much of their missing force sits at outer faces that a switch WITHOUT C1 would close?
  g = the larger of the two cells' max(h, an);  h = |Phi - 4/3 v E|/(c E);  an = sqrt(1.5) |D - 1/3|;  w = smoothstep((g - 0.3)/0.3)
  (h from the dump's flux, not the rays' |H'|/J: an estimate.)
RULE (before any number), own depth 30 - 1000: share with w = 0 >= 2/3: worth C++. <= 1/3: dead. Between: ask."""
import contextlib, io, os, sys
import numpy as np
with contextlib.redirect_stdout(io.StringIO()) as o:
    exec(compile(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'f8size.py')).read(), 'f8size', 'exec'))
print(o.getvalue().split('\n')[0])
if not a.tensor: sys.exit('FATAL: --tensor needed')
hh = np.sqrt(sum((G(v, 'vet_phi%d' % (n + 1)) - 4/3*G(h, u)*E)**2 for n, u in enumerate(('velx', 'vely', 'velz'))))/(c*E)
D = {s: G(w, [q for q in w if q.endswith(s)][0]) for s in ('11', '22', '33', '12', '13', '23')}
an = np.sqrt(1.5*(sum((D[s] - 1/3)**2 for s in ('11', '22', '33')) + 2*sum(D[s]**2 for s in ('12', '13', '23'))))
g = np.maximum(hh, an); g = np.maximum(g[..., :-1], g[..., 1:]); y = np.clip((g - .3)/.3, 0, 1); wn = y*y*(3 - 2*y)
f = (t[..., :-1] > 3) & (t[..., 1:] < .3)
print('%-10s %7s %9s | share%% of the miss: %6s %8s %8s %6s | opened by: %7s %7s | thin an 50/84/97.5%%' % ('own depth', 'cells', 'missing%', 'w = 0', '0 - 0.5', '0.5 - 1', 'w = 1', 'thin h', 'thin an'))
for lo, hi in ((30, 1e3), (.01, 30)):
    s = f & (T[..., :-1] > lo) & (T[..., :-1] <= hi); s[..., 0] = False
    x, F_, W, H, A = miss[..., :-1][s], force[..., :-1][s], wn[s], hh[..., 1:][s], an[..., 1:][s]
    if not len(x): continue
    p = lambda k: 100*x[k].sum()/x.sum()
    print('%-10s %7d %+9.2f | %28.1f %8.1f %8.1f %6.1f | %18.1f %7.1f | %.3f %.3f %.3f' % ('%g - %g' % (lo, hi), len(x), 100*x.sum()/F_.sum(), p(W == 0), p((W > 0) & (W <= .5)), p((W > .5) & (W < 1)), p(W == 1), p(H > .3), p(A > .3), *np.percentile(A, (50, 84, 97.5))))
