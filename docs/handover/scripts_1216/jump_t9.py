#!/usr/bin/env python3
"""Share of cells (and of rays) that touch a jump of chi or S above the ray cut.

  python3 jump_t9.py HYDRO_W.bin VET.bin X1GRID.txt ROSSELAND.txt CUT WIDTH DT [--planck PLANCK.txt] [--vis DIR] [--zones 8]

HYDRO_W.bin  hydro_w dump (dens, eint)        VET.bin  vet dump of the same time (vet_e)
X1GRID.txt   <basename>.x1grid.txt of the run ROSSELAND.txt  its star_opac_table
CUT          first shell above the ray cut, counted from 0 at the inner edge ("CLEAN ray cut ... -> CUT" in the log)
WIDTH        lateral cell width of the finest cells in radians (dtheta)
DT           time step in s
--planck     star_planck_table: kappa_P in S (else 1 - 0.34/kappa_R)
--vis        directory with bin_convert.py (and athpack.py); default: $ATHENAK/vis/python, then the current directory

Needs numpy and bin_convert.py.  One column of blocks is worked on at a time; the two dumps are held in memory once.
Blocks of a layered mesh are grouped by their lateral box.  A column's outermost cells have no lateral neighbour
here: they are left out of the cell shares.  Rays: the 7 x 18 set, the cells of one shell that a ray's strips cross,
the column continued periodically sideways.  T: (E/a)^(1/4) where tau per cell > 0.3, else the ideal gas's.
"""
import argparse
import os
import sys
import numpy as np
AR, CL = 7.5657e-15, 2.99792458e10
P = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
for a in ('hydro', 'vet', 'x1grid', 'rosseland'):
    P.add_argument(a)
P.add_argument('cut', type=int)
P.add_argument('width', type=float)
P.add_argument('dt', type=float)
P.add_argument('--planck')
P.add_argument('--vis')
P.add_argument('--zones', type=int, default=8)
A = P.parse_args()
sys.path[:0] = [d for d in (A.vis, os.path.join(os.environ.get('ATHENAK', '.'), 'vis/python'), '.') if d]
import bin_convert as bc  # noqa: E402


def table(name):   # log10 kappa on (log10 T, log10 rho); the grid line "nT nD lTmin dlT lDmin dlD", commented or not
    grid, val = None, []
    for s in open(name):
        w = s.lstrip('# ').split()
        if grid is None and len(w) == 6 and all(c in '0123456789.+-eE ' for c in ' '.join(w)):
            g = [float(x) for x in w]
            if g[0] > 10 and g[1] > 10 and g[0] == int(g[0]) and g[1] == int(g[1]):
                grid = g
                continue
        if s.strip() and s[0] != '#':
            val += [float(x) for x in w]
    n, m = int(grid[0]), int(grid[1])
    if len(val) != n*m:
        sys.exit('%s: %d values, the grid line says %d x %d' % (name, len(val), n, m))
    tab = np.array(val).reshape(n, m)

    def kap(T, rho):
        u = np.clip((np.log10(T) - grid[2])/grid[3], 0, n - 1.001)
        v = np.clip((np.log10(rho) - grid[4])/grid[5], 0, m - 1.001)
        i, j = u.astype(int), v.astype(int)
        u, v = u - i, v - j
        return 10**((1-u)*((1-v)*tab[i, j] + v*tab[i, j+1]) + u*((1-v)*tab[i+1, j] + v*tab[i+1, j+1]))
    return kap


def diffs(q, ax):    # q(i) - q(i-1), q(i+1) - q(i); 0 at the ends
    d = np.diff(q, axis=ax)
    z = np.zeros([1 if a == ax else q.shape[a] for a in range(3)])
    return np.concatenate([z, d], ax), np.concatenate([d, z], ax)


def ends(f, ax):     # (no test without both neighbours)
    s = [slice(None)]*3
    for e in (0, -1):
        s[ax] = e
        f[tuple(s)] = False
    return f


def clipped(q):      # the limited slope is clipped: neighbour differences of opposite sign or more than 3 : 1
    F = np.zeros(q.shape, bool)
    for ax in range(3):
        a, b = diffs(q, ax)
        f = (a*b <= 0) | (abs(a) > 3*abs(b)) | (abs(b) > 3*abs(a))
        F |= ends(f & (abs(a) + abs(b) > 1e-6*abs(q)), ax)   # (rounding of the dump is no slope)
    return F


def step(q):         # the largest change to a neighbour
    return np.max([np.maximum(abs(a), abs(b)) for a, b in (diffs(q, x) for x in range(3))], axis=0)


def grow(F):         # plus the touching cells
    G = F.copy()
    for ax in range(3):
        a, b = [slice(None)]*3, [slice(None)]*3
        a[ax], b[ax] = slice(1, None), slice(None, -1)
        G[tuple(a)] |= F[tuple(b)]
        G[tuple(b)] |= F[tuple(a)]
    return G


def crossed(X, Y):   # the cells (k, j) that a reader's 4 strips cross, from the reader back
    sx, sy, X, Y, C = (-1 if X > 0 else 1), (-1 if Y > 0 else 1), abs(X), abs(Y), {(0, 0)}
    for u in (.25, .75):
        for v in (.25, .75):
            e = sorted([((q+1-u)/X, 0) for q in range(int(X+u))] + [((q+1-v)/Y, 1) for q in range(int(Y+v))])
            j = k = 0
            for _, s in e:
                j, k = j + (s == 0), k + (s == 1)
                C.add((sy*k, sx*j))
    return C


x7 = np.polynomial.legendre.leggauss(7)[0]
DIR = [(np.sqrt(1-m*m)*np.cos(f), np.sqrt(1-m*m)*np.sin(f), m) for m in x7 for f in 2*np.pi*(np.arange(18)+.5)/18]


def paths(e, c, t, p):   # per direction of the set: the lateral shift in cells through a shell of dr/r = e
    er = np.array([np.sin(t)*np.cos(p), np.sin(t)*np.sin(p), np.cos(t)])
    et = np.array([np.cos(t)*np.cos(p), np.cos(t)*np.sin(p), -np.sin(t)])
    ep = np.array([-np.sin(p), np.cos(p), 0.])
    out = []
    for d in DIR:
        mu, a, b = np.dot(d, er), np.dot(d, et), np.dot(d, ep)
        q = (1+e if mu > 0 else 1.)*np.hypot(a, b)
        far = np.sqrt(max((1+e)**2 - q*q, 0))
        ln = 2*far if mu > 0 and q >= 1 else far - np.sqrt(max(1 - q*q, 0))
        X, Y = ln*a/c + 1e-12, ln*b/c + 1e-12
        out.append((crossed(X, Y), 1 + abs(X) + abs(Y)))
    return out


TEST = ['any clipped slope', '1-exp(-tau) changes > 0.01', '1-exp(-tau) changes > 0.1', '1-exp(-tau) changes > 0.3',
        'no number: S x change of 1-exp(-tau) > change of J']
g = [s.split() for s in open(A.x1grid)]
ng = int(g[0][g[0].index('=') + 1]) if g[0][0] == '#' and '=' in g[0] else 0
g = np.array([[float(v) for v in s[:4]] for s in g if len(s) >= 4 and s[0] != '#'])[ng:]
kR, kP = table(A.rosseland), table(A.planck) if A.planck else None
H, V = bc.read_binary(A.hydro), bc.read_binary(A.vet)
if abs(H['time'] - V['time']) > 1e-3*A.dt:
    print('### the two dumps have different times: %g %g' % (H['time'], V['time']))


def key(b):
    return tuple(np.round(b[2:6], 9))


iv = {key(b) + (int(l[0]),): m for m, (b, l) in enumerate(zip(V['mb_geometry'], V['mb_logical']))}
col = {}
for m, (b, l) in enumerate(zip(H['mb_geometry'], H['mb_logical'])):
    col.setdefault(key(b), []).append((int(l[0]), m))
n1 = np.asarray(H['mb_data']['dens'][0]).shape[2]
top = n1*(1 + max(l for c in col.values() for l, _ in c))
edge = np.linspace(A.cut, top, A.zones + 1).astype(int)
Z = np.zeros((A.zones, len(TEST), 5))     # cells, clipped, with touching, rays, steps: hit
N = np.zeros((A.zones, 3))                # cells, rays, steps
tz = [[] for _ in range(A.zones)]
runs = []     # (a layered mesh: the same lateral box can come back further out)
for k2, c in sorted(col.items()):
    for x in sorted(c):
        if runs and runs[-1][0] == k2 and runs[-1][1][-1][0] == x[0] - 1:
            runs[-1][1].append(x)
        else:
            runs.append((k2, [x]))
for k2, c in runs:
    i0 = c[0][0]*n1
    w = (k2[1] - k2[0])/np.asarray(H['mb_data']['dens'][0]).shape[1]     # this column's cells
    if max(A.cut - i0, 0) >= len(c)*n1:
        continue
    get = lambda Q, v, ix: np.concatenate([np.asarray(Q['mb_data'][v][m], float) for m in ix], 2)  # noqa: E731
    rho, eint = get(H, 'dens', [m for _, m in c]), get(H, 'eint', [m for _, m in c])
    E = get(V, 'vet_e', [iv[k2 + (l,)] for l, _ in c])
    r, dr = g[i0:i0+rho.shape[2], 2], g[i0:i0+rho.shape[2], 3]
    width = A.width*max(1, round(w/A.width))
    TE = (np.maximum(E, 1e-30)/AR)**.25
    Tg = np.clip(eint*(2/3.)*.62*1.6726e-24/(1.3807e-16*rho), .3*TE, 3*TE)
    T = np.where(kR(TE, rho)*rho*dr > .3, TE, Tg)
    k = kR(T, rho)
    chi = k*rho
    ep = np.clip((kP(T, rho)/k) if kP else (1 - .34/k), 1e-6, 1)
    S = (1 - ep)*E + ep*AR*T**4
    tau = np.maximum(chi*dr, chi*r*width)
    a = -np.expm1(-tau)
    any_ = clipped(chi) | clipped(S)
    da = step(a)
    F = [any_] + [any_ & (da > q) for q in (.01, .1, .3)] + [S*da > step(E)]
    G = [grow(f) for f in F]
    th, ph = .5*(k2[0] + k2[1]), .5*(k2[2] + k2[3])
    for z in range(A.zones):
        lo, hi = max(edge[z] - i0, 0), min(edge[z+1] - i0, rho.shape[2])
        if hi <= lo:
            continue
        s = (slice(1, -1), slice(1, -1), slice(lo, hi))
        N[z, 0] += G[0][s].size
        tz[z] += [np.percentile((chi*dr)[s], q) for q in (5, 50, 95)]
        for q, (f, gg) in enumerate(zip(F, G)):
            Z[z, q, 1] += f[s].sum()
            Z[z, q, 2] += gg[s].sum()
        sub = [gg[:, :, lo:hi] for gg in G]
        for C, st in paths(np.median((dr/r)[lo:hi]), width, th, ph):
            N[z, 1] += sub[0].size
            N[z, 2] += st*sub[0].size
            for q, gg in enumerate(sub):
                if not gg.any():
                    continue
                h = np.zeros(gg.shape, bool)
                for kk, jj in C:
                    h |= np.roll(np.roll(gg, -kk, 0), -jj, 1)
                Z[z, q, 3] += h.sum()
                Z[z, q, 4] += st*h.sum()
print('%s  t = %g s, %d columns of blocks, shells %d .. %d; q dr = %.1e .. %.1e' % (
    A.hydro, H['time'], len(col), A.cut, top - 1, (g[A.cut:top, 3]/(CL*A.dt)).min(), (g[A.cut:top, 3]/(CL*A.dt)).max()))
print('% of the cells | with touching cells | rays that cross one | their share of the strips\' cell steps')
for z in list(range(A.zones)) + [-1]:
    s = slice(None) if z < 0 else slice(z, z + 1)
    if N[s, 0].sum() == 0:
        continue
    if z < 0:
        print('ALL SHELLS')
    else:
        t = np.array(tz[z]).reshape(-1, 3)
        print('shells %d .. %d, r %.3e .. %.3e, tau_R per cell (5, 50, 95 %%): %.1e %.1e %.1e' % (
            (edge[z], edge[z+1] - 1, g[edge[z], 2], g[edge[z+1] - 1, 2]) + tuple(np.median(t, 0))))
    for q, nm in enumerate(TEST):
        v = Z[s, q].sum(0)
        print('   %-52s %6.1f | %6.1f | %6.1f | %6.1f' % (nm, 100*v[1]/N[s, 0].sum(), 100*v[2]/N[s, 0].sum(),
                                                      100*v[3]/N[s, 1].sum(), 100*v[4]/N[s, 2].sum()))
