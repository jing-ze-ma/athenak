#!/usr/bin/env python3
"""F7 (WAVEBOX): does the rays' lateral rule for chi, S change the radiation force of a star,
and which rule is nearer to a 2x finer answer?  Forms: ln (the code: exp(linear in ln), one
segment per stencil cell above a ratio of 4), plain (linear chi, S below 4), corner (one
segment per stencil cell everywhere).

  python3 ray_force.py X.hydro_w.N.bin --vet X.vet.M.bin --vett DIR [--table F] [--grid F]

Both dumps of the same cycle.  Reads only; needs lat_chi.py beside it.  Formal solve on a
slab with the star's dr, r dtheta per shell and the code's segment, 6 x 18 directions,
S = a T^4; force = -div(D E), E from the dump, D from the rays.  Not in it: curvature,
velocity, feedback.
RULE, per force (radial, lateral), tau 0.1-30.  MATTERS: rms change against ln > 1 % of the
rms force in a shell.  BETTER: 2x coarse error, rms and mean, below ln's against all three
fine solutions.
"""
import argparse
import sys
from multiprocessing import get_context

import numpy as np

import lat_chi

FORMS = ('ln', 'plain', 'corner')


def weights(t):   # VetSegW
    ex, sm = np.exp(-t), t < 1e-3
    g = (1 - ex)/np.where(sm, 1, t)
    return (ex, np.where(sm, t*(.5 - t*(1/6 - t/24)), 1 - g),
            np.where(sm, t*(.5 - t*(1/3 - t/8)), g - ex))


def segment(iu, su, s0, hu, h0):   # VetSegSplit, emit = 3
    ht = hu + h0
    gf, gb = (s0 - su)/ht, su - iu
    mm = np.where(gb*gf > 0, np.where(abs(gb) < abs(gf), gb, gf), 0.)
    sf = su + hu*np.where((hu > h0) & (su > s0),
                          gf + (hu - h0)/ht*((1 - np.exp(-hu))*mm - gf), gf)
    a, b, c = weights(hu)
    ia = iu*a + c*su + b*sf
    a, b, c = weights(h0)
    return ia*a + c*np.where((h0 > hu) & (s0 > su), sf + (h0 - hu)/ht*(s0 - sf), sf) + b*s0


def sweep(arg):
    form, lev, d = arg
    chi, src = G[lev]
    mu, n2, n3, w = DIRS[d]
    n, up, am = len(chi), mu > 0, abs(mu)
    out = np.empty(chi.shape, np.float32)
    iu = None
    for i in (range(n) if up else range(n - 1, -1, -1)):
        if up and i == 0:
            iv = src[0] - mu*(src[1] - src[0])/(R[1] - R[0])/chi[0]
        elif not up and i == n - 1:
            a, b, c = weights(chi[i]*(RF[-1] - R[i])/am)
            iv = (b + c)*src[i]
        else:
            u = i - 1 if up else i + 1
            ds, do = abs(R[i] - R[u])/am, abs((RF[i] if up else RF[i + 1]) - R[i])/am
            fj, fk = -ds*n2/(R[i]*DTH*lev), -ds*n3/(R[i]*DTH*lev)
            j, k = int(np.floor(fj)), int(np.floor(fk))
            uj, uk = fj - j, fk - k
            q = [((uk if a else 1 - uk)*(uj if b else 1 - uj), k + a, j + b)
                 for a in (0, 1) for b in (0, 1)]
            c, s, v = [[np.roll(f, (-x, -y), (0, 1)) for _, x, y in q]
                       for f in (chi[u], src[u], iu)]

            def mean(z):
                return sum(p[0]*x for p, x in zip(q, z))

            def corner():
                return mean([segment(x, y, src[i], z*(ds - do), chi[i]*do)
                             for x, y, z in zip(v, s, c)])
            if form == 'corner':
                iv = corner()
            else:
                cu, su = ((mean(c), mean(s)) if form == 'plain' else
                          [np.exp(mean([np.log(x) for x in z])) for z in (c, s)])
                iv = segment(mean(v), su, src[i], cu*(ds - do), chi[i]*do)
                edge = np.max(c, 0) > 4*np.min(c, 0)
                if edge.any():
                    iv = np.where(edge, corner(), iv)
        iu = np.maximum(iv, 0)
        out[i] = iu
    return d, out


def coarse(f):
    s = f.shape
    return f.reshape(*s[:-2], s[-2]//2, 2, s[-1]//2, 2).mean((-3, -1))


def force(pool, form, lev, e):   # -div(D E): r faces by depth, lateral faces plain
    m = np.zeros((7, *e.shape))
    for d, v in pool.imap_unordered(sweep, [(form, lev, d) for d in range(len(DIRS))]):
        mu, n2, n3, w = DIRS[d]
        for c, x in enumerate((1, mu*mu, mu*n2, mu*n3, n2*n2, n2*n3, n3*n3)):
            m[c] += w*x*v
    rr, r2, r3, p22, p23, p33 = m[1:]/m[0]*e
    dr, dl = np.diff(RF)[:, None, None], (R*DTH*lev)[:, None, None]
    h = G[lev][0]*dr
    wl = h[1:]/(h[1:] + h[:-1])
    out = np.full((3, *e.shape), np.nan)
    for c, (a, b, g) in enumerate(((rr, r2, r3), (r2, p22, p23), (r3, p23, p33))):
        f = wl*a[:-1] + (1 - wl)*a[1:]
        out[c, 1:-1] = (-(f[1:] - f[:-1])/dr[1:-1] - ((np.roll(b, -1, 2) - np.roll(b, 1, 2)
                        + np.roll(g, -1, 1) - np.roll(g, 1, 1))/2/dl)[1:-1])
    return out[:, SEL]


ap = argparse.ArgumentParser(description=__doc__,
                             formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument('dump')
ap.add_argument('--vet', required=True)
ap.add_argument('--vett', required=True)
ap.add_argument('--table')
ap.add_argument('--grid')
ap.add_argument('--workers', type=int, default=48)
a = ap.parse_args()
h, deck, tab, rf, f, tu, du, ku, gm1 = lat_chi.load(a)
import vett   # noqa: E402  (its path is set by lat_chi.load)
z = vett.read_bin(a.vet)
if z['cycle'] != h['cycle']:
    sys.exit('FATAL: cycles %d and %d differ' % (h['cycle'], z['cycle']))
me, rv = deck['mesh'], deck.get('rad_vet') or deck['rad_m1']
if [me.get('ix%d_bc' % d) for d in (2, 3)] != ['periodic']*2:
    sys.exit('FATAL: needs a wedge periodic in x2 and x3')
DTH = (float(me['x2max']) - float(me['x2min']))/int(me['nx2'])
dph = (float(me['x3max']) - float(me['x3min']))/int(me['nx3'])
if abs(dph/DTH - 1) > 1e-6:
    sys.exit('FATAL: dtheta and dphi differ')
d = np.moveaxis(h['dens'].astype(float), 2, 0)
t = gm1*np.moveaxis(h['eint'].astype(float), 2, 0)/d*tu
chi = d*ku*lat_chi.kappa(tab, t, d*du)
tau = np.cumsum((chi.mean((1, 2))*np.diff(rf))[::-1])[::-1]
lo = max(np.where(tau < 1000)[0][0] - 1, 0)
hi = min(np.where(tau > .01)[0][-1] + 2, len(tau))
if (f[(tau > .1) & (tau < 30)] != 1).any():   # (outside: spread over the fine cells)
    sys.exit('FATAL: coarser layers at tau 0.1-30')
E = np.moveaxis(z['vet_e'].astype(float), 2, 0)[lo:hi]
src = float(rv['arad'])*(t[lo:hi]/tu)**4
chi, tau, RF = chi[lo:hi], tau[lo:hi], rf[lo:hi + 1]
R = .5*(RF[1:] + RF[:-1])
deep = (src[1].mean()/E[1].mean())
print('cycle %d, shells %d-%d, a T^4/E at the bottom %.6f (must be 1)' %
      (h['cycle'], lo, hi - 1, deep))
if abs(deep - 1) > .01:
    sys.exit('FATAL: a T^4 and E differ in opaque gas: units')
SEL = np.where((tau > .1) & (tau < 30))[0]
G = {1: (chi, src), 2: (coarse(chi), coarse(src))}
x, wx = np.polynomial.legendre.leggauss(6)
DIRS = []
for n, (mu, w) in enumerate(zip(x, wx)):
    for p in range(18):
        ph, s = 2*np.pi*(p + .25 + .5*(n % 2))/18, np.sqrt(1 - mu*mu)
        DIRS.append((mu, s*np.cos(ph), s*np.sin(ph), w/36))
X = {}
with get_context('fork').Pool(a.workers) as pool:
    for fm in FORMS:
        for lev in (1, 2):
            X[fm, lev] = force(pool, fm, lev, E if lev == 1 else coarse(E))
for name, c in (('radial', slice(0, 1)), ('lateral', slice(1, 3))):
    def rms(q):
        return 100*np.sqrt((q[c]**2).sum(0).mean((1, 2)))

    def mean(q):
        return 100*np.sqrt((q[c].mean((2, 3))**2).sum(0))
    b = rms(X['ln', 1])/100
    for fm in FORMS[1:]:
        u, v = [g(X[fm, 1] - X['ln', 1])/b for g in (rms, mean)]
        k, win = u.argmax(), True
        print('%s force, %s against ln: worst rms %.3f %% at tau %.3g, worst mean %.3f %%; '
              '> 1 %% in %d of %d shells, tau up to %.3g' % (name, fm, u[k], tau[SEL[k]],
              v.max(), (u > 1).sum(), len(u), max(tau[SEL][u > 1], default=0)))
        for ref in FORMS:
            tr = coarse(X[ref, 1])
            e = [[(g(X[y, 2] - tr)/rms(tr)*100).mean() for g in (rms, mean)]
                 for y in ('ln', fm)]
            win = win and e[1][0] < e[0][0] and e[1][1] < e[0][1]
            print('   2x coarse error, fine = %-6s: ln rms %.3f mean %.4f | %s rms %.3f mean '
                  '%.4f' % (ref, *e[0], fm, *e[1]))
        print('   RULE: %s, %s' % ('MATTERS' if u.max() > 1 else 'below 1 %',
                                   'BETTER' if win else 'NOT better than ln'))
