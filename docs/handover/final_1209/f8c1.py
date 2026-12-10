#!/usr/bin/env python3
"""f8c1.py: arguments of f8size.py, --tensor needed. Needs f8size.py, lat_chi.py beside it. Reads only.
Opaque 3|0.3 cliff cells: what opens the thin share w in the THIN cell outside them, the gas's emission or the light?
  h  = |Phi - 4/3 v E|/(c E) of the thin cell;  b = |a T^4/E - 1|/1.5: what thermal imbalance alone adds to C1/1.5 (C1 = <|I - S|>/J),
       an upper estimate (S = B; scattering moves S towards J);  an = sqrt(1.5) |D - 1/3|: 0 isotropic light, 1 a beam
  w opens at 0.3.  Share of the opaque cells' missing force by class, sum = 100 %:
  H: h >= 0.3 | B: h < 0.3, b >= 0.3 | O: neither (then C1 is light of many directions whose net flux cancels, or my b is too low)
RULE (before any number): B >= 2/3 of the part with h < 0.3, with a median an < 0.1 there: the emission opens w, C1 with J instead of S is
  worth a test. B <= 1/3: that form is dead. Between: both."""
import contextlib, io, os, sys
import numpy as np
with contextlib.redirect_stdout(io.StringIO()) as o:
    exec(compile(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'f8size.py')).read(), 'f8size', 'exec'))
print(o.getvalue().split('\n')[0])
if not a.tensor: sys.exit('FATAL: --tensor needed')
hh = np.sqrt(sum((G(v, 'vet_phi%d' % (n + 1)) - 4/3*G(h, u)*E)**2 for n, u in enumerate(('velx', 'vely', 'velz'))))/(c*E)
be = float(rv['arad'])*(gm1*G(h, 'eint')/d)**4/E
D = {s: G(w, [q for q in w if q.endswith(s)][0]) for s in ('11', '22', '33', '12', '13', '23')}
an = np.sqrt(1.5*(sum((D[s] - 1/3)**2 for s in ('11', '22', '33')) + 2*sum(D[s]**2 for s in ('12', '13', '23'))))
dp = (T > 30) & (T <= 1e4)   # check: a T^4/E of opaque deep cells must be 1
print('check: a T^4/E in cells of depth > 3 each, own depth 30 - 1e4: median %.4f' % np.median(be[dp & (t > 3)]))
f = (t[..., :-1] > 3) & (t[..., 1:] < .3)
print('%-12s %-3s %8s %9s %8s | thin cell, median: %7s %8s %7s %7s' % ('own depth', '', 'cells', 'missing%', 'share%', 'h', 'aT4/E', 'b', 'an'))
for lo, hi in ((30, 1e3), (.01, 30)):
    s = f & (T[..., :-1] > lo) & (T[..., :-1] <= hi); s[..., 0] = False
    x, F_, H, B = miss[..., :-1][s], force[..., :-1][s], hh[..., 1:][s], be[..., 1:][s]; A, b = an[..., 1:][s], np.abs(B - 1)/1.5
    if not len(x): continue
    for nm_, k in (('all', H >= 0), ('H', H >= .3), ('B', (H < .3) & (b >= .3)), ('O', (H < .3) & (b < .3))):
        if k.any(): print('%-12s %-3s %8d %+9.2f %8.1f | %25.3f %8.3f %7.3f %7.3f' % ('%g - %g' % (lo, hi), nm_, k.sum(), 100*x[k].sum()/F_[k].sum(), 100*x[k].sum()/x.sum(), *(np.median(q[k]) for q in (H, B, b, A))))
