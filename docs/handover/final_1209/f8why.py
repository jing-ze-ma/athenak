#!/usr/bin/env python3
"""f8why.py: same arguments as f8size.py (needs it and lat_chi.py beside it). Splits the missing radial force by cause.
  h   = largest |Phi'|/(c E) of the cell and its two x1 neighbours (Phi' = Phi - 4/3 v E): stand-in for |H'|/J, which
        opens the thin share w of the cell's x1 faces at 0.3. w can also open by C1, which no dump has: h < 0.3 does NOT prove w = 0
  vel = chi [mean over the two faces of (a E)_f - (a E)_c]/c, a = 4/3 v_r, (a E)_f = mean a x mean E (no slip): a
        measuring error of Phi - F where v_r bends, no missing force
  nb  = missing force of the thin cell facing the opaque one: a term that only moves force across that face has nb = -sum
All in % of the radiation force of the row's own cells, except 'of band' = % of the force at own depth 0.01 - 1e4."""
import contextlib, io, os, sys
import numpy as np
with contextlib.redirect_stdout(io.StringIO()) as o:
    exec(compile(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'f8size.py')).read(), 'f8size', 'exec'))
print(o.getvalue().split('\n')[0])
h1 = np.sqrt(sum((G(v, 'vet_phi%d' % (n + 1)) - 4/3*G(h, u)*E)**2 for n, u in enumerate(('velx', 'vely', 'velz'))))/(c*E)
hm = h1.copy(); hm[..., 1:] = np.maximum(hm[..., 1:], h1[..., :-1]); hm[..., :-1] = np.maximum(hm[..., :-1], h1[..., 1:])
gl = dr[1:]/(dr[1:] + dr[:-1]); m = lambda q: gl*q[..., :-1] + (1 - gl)*q[..., 1:]
af = m(adv)*m(E); vel = np.zeros(d.shape)
vel[..., 1:-1] = (chi/c*vol)[..., 1:-1]*(0.5*(af[..., 1:] + af[..., :-1]) - (adv*E)[..., 1:-1])
nb = np.zeros(d.shape); nb[..., :-1] = miss[..., 1:]
B = force[band & good].sum()
print('force at own depth 0.01 - 1e4: %.4e, at 0.1 - 30: %.4e (code units)' % (B, base))
cl = np.zeros(d.shape, bool); cl[..., :-1] = (t[..., :-1] > 3) & (t[..., 1:] < .3)
sh = np.broadcast_to((Ts > 30) & (Ts <= 100), d.shape)
ab = np.zeros(d.shape); ab[..., :-1] = T[..., :-1] - 0.5*t[..., :-1]     # depth of the gas ABOVE the cell
print('%-46s %9s %9s %9s %9s %9s %9s %9s' % ('', 'cells', 'force,band', 'missing', 'vel', 'nb', 'miss,band', 'above'))
def r(name, s):
    s = s & good; n = int(s.sum())
    if not n: return
    f = force[s].sum(); print('%-46s %9d %9.4f %+9.3f %+9.3f %+9.3f %+9.5f %9.3g' % (name, n, 100*f/B, 100*miss[s].sum()/f,
        100*vel[s].sum()/f, 100*nb[s].sum()/f, 100*miss[s].sum()/B, np.median(ab[s])))
H = ((0, .1), (.1, .2), (.2, .3), (.3, .6), (.6, 1e9))
for name, s in (('opaque cells of 3|0.3 cliffs, own depth 30 - 1000', cl & band & (T > 30) & (T <= 1e3)),
                ('opaque cells of 3|0.3 cliffs, own depth .01 - 30', cl & band & (T <= 30)),
                ('all cells at shell depth 30 - 100', sh), ('  of these not opaque cliff cells', sh & ~cl)):
    r(name[:46], s)
    for lo, hi in H: r('      h %g - %g' % (lo, hi), s & (hm >= lo) & (hm < hi))
