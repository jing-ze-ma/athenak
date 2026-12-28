"""geotests.py: the physics tests that run with the same deck and the same scorer on a
Cartesian box ('cart'), a spherical-polar wedge ('sp') and the cubed sphere ('cs').

The objects (opaque or half-opaque spheres at rest in near-vacuum, vet_test = cyl) sit at
the same Cartesian places in every geometry.  Their exact light is traced here through the
STAIRCASE of cells that the grid makes of them (rho, T of the run's own hydro_w dump), so
the score holds the scheme's error only, not the grid's shape of the sphere."""
import copy
import functools
import hashlib
import inspect
import multiprocessing as mp
import os
import re
import time

import numpy as np

import transfer1d
import pool
import vett

PI = np.pi
# the cubed sphere's panels: the axes a, b, n of rhat ~ tan(xi) a + tan(eta) b + n
# (coordinates/cubed_sphere.hpp, PanelFrame)
PANEL = np.array([((0, 1, 0), (0, 0, 1), (1, 0, 0)), ((-1, 0, 0), (0, 0, 1), (0, 1, 0)),
                  ((0, -1, 0), (0, 0, 1), (-1, 0, 0)), ((0, 1, 0), (-1, 0, 0), (0, 0, 1)),
                  ((1, 0, 0), (0, 0, 1), (0, -1, 0)), ((0, 1, 0), (1, 0, 0), (0, 0, -1))],
                 dtype=float)
# the shell r0, r1 (the box: as wide); the cubed sphere's rays at r/dr < 4 reach too far
SHELL = {'cart': (0.1, 0.7), 'sp': (0.1, 0.7), 'cs': (0.15, 0.65), 'spf': (0.1, 0.7),
         'spt': (0.14, 0.54)}
# 'spt': a 60 x 60 deg wedge as bsg's, its walls' maps bring every direction's light back
# 'spf': sp without side walls, the full sphere with its poles (a wedge's periodic walls
# send the light back in: most of what a shadow holds there)
CENTRE = np.array([0.4/2**0.5, 0.4/2**0.5, 0.0])   # on a cubed-sphere panel edge


def geo_keys(g, n):
    """the mesh of geometry g with n cells across: overrides of geo_objects.athinput."""
    o = {'mesh/nx1': n, 'meshblock/nx1': n, 'mesh/nx2': n, 'meshblock/nx2': n,
         'mesh/nx3': n, 'meshblock/nx3': n}
    r0, r1 = SHELL[g]
    if g == 'cart':
        h = 0.5*(r1 - r0)
        for d, x in zip('123', CENTRE):
            # (float: numpy >= 2's repr of its scalars, np.float64(...), reads as 0)
            o.update({'mesh/x%smin' % d: repr(float(x - h)),
                      'mesh/x%smax' % d: repr(float(x + h)),
                      'mesh/ix%s_bc' % d: 'outflow', 'mesh/ox%s_bc' % d: 'outflow',
                      'rad_vet/implicit_bc_x%smin' % d: 'marshak',
                      'rad_vet/implicit_bc_x%smax' % d: 'marshak'})
        o.update({'mesh/use_spherical_polar': None, 'mesh/ix2_bc': 'outflow'})
    elif g == 'spt':
        o.update({'mesh/x1min': r0, 'mesh/x1max': r1, 'mesh/x2min': repr(PI/3),
                  'mesh/x2max': repr(2*PI/3), 'mesh/x3min': repr(PI/12),
                  'mesh/x3max': repr(5*PI/12)})
    elif g == 'spf':
        o.update({'mesh/nx2': 2*n, 'meshblock/nx2': 2*n, 'mesh/nx3': 4*n,
                  'meshblock/nx3': 2*n, 'mesh/x2min': 0.0, 'mesh/x2max': repr(PI),
                  'mesh/x3max': repr(2*PI), 'mesh/ix2_bc': 'polar',
                  'mesh/ox2_bc': 'polar', 'mesh/use_polar_boundary': 'true'})
    elif g == 'cs':
        for d in '23':
            o.update({'mesh/x%smin' % d: -1.0, 'mesh/x%smax' % d: 1.0,
                      'mesh/ix%s_bc' % d: 'panel', 'mesh/ox%s_bc' % d: 'panel'})
        o.update({'mesh/use_spherical_polar': None, 'mesh/use_cubed_sphere': 'true',
                  'mesh/x1min': r0, 'mesh/x1max': r1})
    return o


KAPPA = 1.0e-6                     # the deck's opacity


def sphere_keys(q, x, rad, chi, t):
    """sphere q of radius rad, opacity chi per length, temperature t at the Cartesian
    point x."""
    p = 'problem/cyl%d_' % q   # (float: numpy >= 2's repr np.float64(...) reads as 0)
    return {p + 'shape': 'sph', p + 'x': repr(float(x[0])), p + 'y': repr(float(x[1])),
            p + 'z': repr(float(x[2])), p + 'r': rad, p + 'rho': chi/KAPPA,
            p + 't': t}


class Grid:
    """cell centres, volumes and the cell that holds a point, for geometry g."""

    def __init__(self, g, n):
        self.g, self.n = g, n
        n1, (r0, r1) = n, SHELL[g]
        self.r0, self.dr = r0, (r1 - r0)/n1
        if g == 'cart':
            h = 0.5*(r1 - r0)
            self.lo, self.dx = CENTRE - h, 2*h/np.array([n1, n, n])
            x = [self.lo[d] + (np.arange(m) + 0.5)*self.dx[d]
                 for d, m in enumerate((n1, n, n))]
            z, y, x = np.meshgrid(x[2], x[1], x[0], indexing='ij')
            self.x = np.stack([x, y, z], -1)
            self.vol = np.full(x.shape, self.dx.prod())
            return
        f = r0 + self.dr*np.arange(n1 + 1)
        rv = 0.75*(f[1:]**4 - f[:-1]**4)/(f[1:]**3 - f[:-1]**3)
        vr = (f[1:]**3 - f[:-1]**3)/3
        if g in ('sp', 'spf', 'spt'):     # (th0: the first face, n2, n3 cells of pi/2/n)
            self.th0, n2, n3 = {
                'sp': (PI/4, n, n), 'spt': (PI/3, n, n)}.get(g, (0.0, 2*n, 4*n))
            self.da = (PI/3 if g == 'spt' else PI/2)/n
            self.ph0 = PI/12 if g == 'spt' else 0.0
            self.n2, self.n3 = n2, n3
            t = self.th0 + self.da*np.arange(n2 + 1)
            tv = (np.sin(t[1:]) - t[1:]*np.cos(t[1:]) - np.sin(t[:-1]) +
                  t[:-1]*np.cos(t[:-1]))/(np.cos(t[:-1]) - np.cos(t[1:]))
            ph = self.ph0 + self.da*(np.arange(n3) + 0.5)
            p, t2, r = np.meshgrid(ph, tv, rv, indexing='ij')
            self.x = np.stack([r*np.sin(t2)*np.cos(p), r*np.sin(t2)*np.sin(p),
                               r*np.cos(t2)], -1)
            self.vol = np.broadcast_to((np.cos(t[:-1]) - np.cos(t[1:]))[None, :, None] *
                                       vr*self.da, r.shape)
            return
        u = np.tan(PI/4*(2*(np.arange(n) + 0.5)/n - 1))
        b, a = np.meshgrid(u, u, indexing='ij')           # (eta along x3, xi along x2)
        q = (PANEL[:, None, None, 0]*a[None, ..., None] +
             PANEL[:, None, None, 1]*b[None, ..., None] + PANEL[:, None, None, 2])
        d2 = (q**2).sum(-1)
        om = ((1 + a**2)*(1 + b**2)/d2**1.5)*(PI/2/n)**2
        q = (q/np.sqrt(d2)[..., None]).reshape(6*n, n, 1, 3)
        self.x = q*rv[None, None, :, None]
        self.vol = om.reshape(6*n, n, 1)*vr

    def index(self, p):
        """the flat index (k, j, i order) of the cell that holds each point, -1 outside"""
        n = n1 = self.n
        if self.g == 'cart':
            q = np.floor((p - self.lo)/self.dx).astype(np.int64)
            ok = ((q >= 0) & (q < np.array([n1, n, n]))).all(-1)
            return np.where(ok, (q[..., 2]*n + q[..., 1])*n1 + q[..., 0], -1)
        r = np.sqrt((p**2).sum(-1))
        i = np.floor((r - self.r0)/self.dr).astype(np.int64)
        ok = (i >= 0) & (i < n1)
        if self.g in ('sp', 'spf', 'spt'):
            t = np.arccos(np.clip(p[..., 2]/np.maximum(r, 1e-30), -1, 1))
            j = np.floor((t - self.th0)/self.da).astype(np.int64)
            k = np.floor((np.arctan2(p[..., 1], p[..., 0]) - self.ph0) /
                         self.da).astype(np.int64)
            ok &= (j >= 0) & (j < self.n2)
            k %= self.n3                 # (the periodic phi walls: the wedge's images)
            return np.where(ok, (k*self.n2 + j)*n1 + i, -1)
        c = np.stack([(p*PANEL[q, 2]).sum(-1) for q in range(6)], -1)
        m = c.argmax(-1)
        cn = np.maximum(np.take_along_axis(c, m[..., None], -1)[..., 0], 1e-30)
        fa, fb = PANEL[m, 0], PANEL[m, 1]
        j = np.floor((np.arctan((p*fa).sum(-1)/cn)/(PI/2) + 0.5)*n).astype(np.int64)
        k = np.floor((np.arctan((p*fb).sum(-1)/cn)/(PI/2) + 0.5)*n).astype(np.int64)
        j, k = np.clip(j, 0, n - 1), np.clip(k, 0, n - 1)
        return np.where(ok, ((m*n + k)*n + j)*n1 + i, -1)

    def within(self, q, npt, seed=7):
        """npt points spread evenly over the volume of each cell q (its flat index): (npt,
        cells, 3); drawn in a box around its centre, kept where index() gives the cell"""
        x, h = self.x.reshape(-1, 3)[q], 1.8*self.vol.max()**(1/3)
        rng, out = np.random.default_rng(seed), np.zeros((npt, len(q), 3))
        n = np.zeros(len(q), dtype=int)
        while (n < npt).any():
            p = x + h*(rng.random(x.shape) - 0.5)
            ok = (self.index(p) == q) & (n < npt)
            out[n[ok], np.nonzero(ok)[0]] = p[ok]
            n[ok] += 1
        return out


def directions(n, seed=3):
    """n directions spread evenly over the sphere (Fibonacci), turned off the axes (seed:
    the turn)."""
    k = np.arange(n) + 0.5
    mu, ph = 1 - 2*k/n, PI*(1 + 5**0.5)*k
    s = np.sqrt(1 - mu**2)
    q, _ = np.linalg.qr(np.random.default_rng(seed).normal(size=(3, 3)))
    return np.stack([s*np.cos(ph), s*np.sin(ph), mu], 1) @ q.T


def theta_wrap(p, u, a=PI/4, b=3*PI/4):
    """rays (points p, directions u) beyond a theta wall of the periodic wedge (pi/4 to
    3 pi/4): back in at the other wall with the same components along (r, theta, phi)"""
    r = np.sqrt((p**2).sum(1))
    t = np.arccos(np.clip(p[:, 2]/r, -1, 1))
    q = np.nonzero((t < a) | (t >= b))[0]
    if len(q):
        f = np.arctan2(p[q, 1], p[q, 0])
        t1 = np.where(t[q] < a, t[q] + b - a, t[q] - b + a)

        def basis(th):
            st, ct, sf, cf = np.sin(th), np.cos(th), np.sin(f), np.cos(f)
            return np.stack([np.stack([st*cf, st*sf, ct], -1),
                             np.stack([ct*cf, ct*sf, -st], -1),
                             np.stack([-sf, cf, 0*f], -1)], 1)
        b0, b1 = basis(t[q]), basis(t1)
        u[q] = np.einsum('ai,aij->aj', np.einsum('aij,aj->ai', b0, u[q]), b1)
        p[q] = r[q, None]*b1[:, 0]


def follow(grid, chi, src, p, u, own, tr, out, ds, smax):
    """trace's loop: the light the rays (points p, directions u away from the reader,
    transmission tr so far) pick up over the length smax in steps ds, added to out[own];
    chi, src flat with the entry [-1] for outside the mesh"""
    p = p + 0.5*ds*u
    for _ in range(int(np.ceil(smax/ds))):
        if grid.g in ('sp', 'spt'):
            theta_wrap(p, u, *((PI/3, 2*PI/3) if grid.g == 'spt' else ()))
        c = grid.index(p)
        a = np.exp(-chi[c]*ds)
        out += np.bincount(own, tr*(1 - a)*src[c], len(out))
        tr = tr*a
        go = tr > 1e-6
        own, p, u, tr = own[go], p[go] + ds*u[go], u[go], tr[go]
    return out


# the exact light of the tests' own starts: minutes of numpy that depend on the grid, the
# start's chi and source and the numbers below, not on the code under test.  Written by
# make_exact_light.py with these same functions
EXACT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ref', 'exact_light.npz')
EXACT_NEW = os.environ.get('VET_EXACT_NEW', '')     # (a directory: keep what is computed)


def exact_source():
    """md5 of all that the kept functions compute with: the source text of Grid, of theirs and
    of every function and constant of this file they lead to.  An answer of another source is
    not used"""
    skip, seen = ('_TM', 'TRACE_PROCS'), {}     # (they change no answer)
    todo = ['Grid'] + [f.__name__ for f in KEPT]
    while todo:
        n = todo.pop()
        v = globals().get(n)
        if n in seen or n in skip or v is None or inspect.ismodule(v):
            continue
        if not callable(v):
            seen[n] = v.tobytes() if isinstance(v, np.ndarray) else repr(v).encode()
            continue
        seen[n] = inspect.getsource(v).strip().encode()
        code = [getattr(inspect.unwrap(q), '__code__', None) for q in (
            vars(v).values() if inspect.isclass(v) else (v,))]
        while code:
            q = code.pop()
            if inspect.iscode(q):
                todo += q.co_names
                code += q.co_consts
    return hashlib.md5(b'\n'.join(n.encode() + b'\n' + seen[n] for n in sorted(seen))
                       ).hexdigest()


def kept(f):
    """f(grid, chi, src, ...) read from EXACT when it holds this very call (chi and the source
    to single precision, the points to 1e-7, every other argument exactly) and was written
    by this very source text (exact_source), else computed: the same numbers, slowly"""
    @functools.wraps(f)
    def g(grid, chi, src, *a, **k):
        h = hashlib.sha256(repr((f.__name__, grid.g, grid.n, sorted(k.items()))).encode())
        for v in (chi, src, *a):
            v = np.asarray(v)
            h.update(repr((v.shape, v.dtype.kind)).encode())
            if v.ndim == 2:         # (points: to 1e-7 of the largest; .37: no tie)
                v = np.floor(1e7*v/np.abs(v).max() + 0.37)
            h.update(v.astype('<f4' if v.dtype.kind == 'f' else '<i8').tobytes())
        key, why = f.__name__ + '_' + h.hexdigest()[:24], 'not in'
        if os.path.exists(EXACT) and not EXACT_NEW:
            with np.load(EXACT) as z:
                if 'source' not in z or str(z['source']) != exact_source():
                    why = 'file out of date:'
                elif key in z:
                    return z[key]
        t = time.time()
        v = f(grid, chi, src, *a, **k)
        if time.time() - t > 5.0 or why != 'not in':
            print('%s: %s %s, computed in %.0f s' % (key, why, os.path.basename(EXACT),
                                                     time.time() - t), flush=True)
        if EXACT_NEW:
            np.save(os.path.join(EXACT_NEW, key + '.' + exact_source() + '.npy'), v)
        return v
    KEPT.append(f)
    return g


KEPT = []


def trace(grid, chi, src, pts, smax, ndir=1000, nsub=6, seed=3, first=False, turn=None):
    """E (= mean of I over directions, 4 pi/c = 1) at the points pts: every ray followed
    back over the length smax through the cells' chi and source src in steps of 1/nsub
    cell; dark where it leaves the mesh, the sp wedge's walls periodic.  first: the first
    half step in the point's own cell (a point nearer a face than half a step would else
    take its first step's chi beyond the face: inside an opaque cell, the outside light).
    turn: a seed; each point's directions turned at random (rays of nearby points no
    longer parallel: their angular errors average out in a cell mean)"""
    ds, u0 = grid.dr/nsub, directions(ndir, seed)
    chi, src = np.append(chi.ravel(), 1e30), np.append(src.ravel(), 0.0)  # ([-1]: out)
    out = np.zeros(len(pts))
    own = np.repeat(np.arange(len(pts)), ndir)
    p, u = np.repeat(pts, ndir, 0), -np.tile(u0, (len(pts), 1))
    if turn is not None and len(pts):
        # (one QR per point: numpy < 1.22, the GPU holders' 1.20, takes no stack; the
        # same LAPACK call per matrix, the same bits as the stacked form)
        rot = np.stack([np.linalg.qr(m)[0] for m in np.random.default_rng(turn).normal(
            size=(len(pts), 3, 3))]).reshape(len(pts), 3, 3)
        u = np.einsum('pdi,pji->pdj', u.reshape(len(pts), ndir, 3), rot).reshape(-1, 3)
    tr = np.ones(len(p))
    if first:
        c = grid.index(p)
        a = np.exp(-chi[c]*0.5*ds)
        out += np.bincount(own, (1 - a)*src[c], len(pts))
        tr = tr*a
        p += 0.5*ds*u
    return follow(grid, chi, src, p, u, own, tr, out, ds, smax)/ndir



def cell_points(grid, q, k, seed=0):
    """points spread evenly over the volume of each cell q (flat index), stratified: one
    at random in each of k^3 equal boxes over the cell (cart) or over a cube about its
    centre that holds it (side 1.1 x its diagonal), those the cell holds kept; (points,
    their cell's place in q)"""
    rng, x = np.random.default_rng(seed), grid.x.reshape(-1, 3)[q]
    if grid.g == 'cart':
        h = grid.dx[None, None]
    else:
        da = grid.da if grid.g in ('sp', 'spf', 'spt') else PI/2/grid.n
        ro = np.sqrt((x**2).sum(-1)) + grid.dr
        h = 1.1*np.sqrt(grid.dr**2 + 2*(ro*da)**2)[:, None, None]
    g = np.stack(np.meshgrid(*[np.arange(k)]*3, indexing='ij'), -1).reshape(-1, 3)
    g = (g + 0.5)/k
    pts, own = [], []
    for a in range(0, len(q), 64):
        b = slice(a, min(a + 64, len(q)))
        hb = h if grid.g == 'cart' else h[b]
        r = rng.random((len(x[b]), len(g), 3))
        p = x[b, None] + hb*(g[None] + (r - 0.5)/k - 0.5)
        ok = grid.index(p) == q[b, None]
        pts.append(p[ok])
        own.append(np.nonzero(ok)[0] + a)
    return np.concatenate(pts), np.concatenate(own)


# trace_mean's worker processes (fork; the chunks are independent, seeded by their place)
TRACE_PROCS = min(8, os.cpu_count() or 1)
_TM = {}


def _tm_chunk(a):
    grid, chi, src, p, smax, ndir, nsub, per, seed = _TM['a']
    return trace(grid, chi, src, p[a:a + per], smax, ndir, nsub, 3, True, 1000*seed + a)


trace_kept = kept(trace)


@kept
def trace_mean(grid, chi, src, q, smax, k=0, ndir=400, nsub=12, seed=0):
    """the exact light's cell means (the code's E is one) over the cells q (flat index):
    trace() at cell_points (k^3 strata), each point with its own turn of the ndir
    directions, the first half step in the point's own cell; steps of 1/nsub cell (k 0:
    3 on cart, all points kept; 6 on the curved meshes, about 40 of the 216 kept)"""
    p, own = cell_points(grid, q, k or (3 if grid.g == 'cart' else 6), 7 + seed)
    per = max(1, min(500_000//ndir, -(-len(p)//8)))   # (chunks: not the machine's)
    _TM.update(a=(grid, chi, src, p, smax, ndir, nsub, per, seed))
    jobs = range(0, len(p), per)
    if TRACE_PROCS > 1 and len(jobs) > 1:
        with mp.get_context('fork').Pool(min(TRACE_PROCS, len(jobs))) as pool:
            v = np.concatenate(pool.map(_tm_chunk, jobs))
    else:
        v = np.concatenate([_tm_chunk(a) for a in jobs])
    n = np.bincount(own, minlength=len(q))
    if not np.all(n > 0):
        raise ValueError('trace_mean: a cell without points (k too small)')
    return np.bincount(own, v, len(q))/n


def cell_exit(grid, c, p, u):
    """the distance from the points p of the cells c along u to where the ray leaves its
    cell (index: any geometry): steps of 1/8 cell, then bisection to 1e-10 cell"""
    lo, st = np.zeros(len(p)), grid.dr/8
    act = np.arange(len(p))
    while len(act):
        act = act[grid.index(p[act] + (lo[act] + st)[:, None]*u[act]) == c[act]]
        lo[act] += st
    for _ in range(30):
        st *= 0.5
        lo += st*(grid.index(p + (lo + st)[:, None]*u) == c)
    return lo + 0.5*st


def _cl_chunk(a):
    grid, chi, src, q, p, own, smax, ndir, nsub, per, seed = _TM['a']
    p, c = p[a:a + per], q[own[a:a + per]]
    rng = np.random.default_rng(1000*seed + a)
    rot = np.stack([np.linalg.qr(m)[0] for m in rng.normal(size=(len(p), 3, 3))])
    u = np.einsum('di,pji->pdj', directions(ndir), rot).reshape(-1, 3)
    p, c, ds = np.repeat(p, ndir, 0), np.repeat(c, ndir), grid.dr/nsub
    back = cell_exit(grid, c, p, u)
    tau = chi.ravel()[c]*(back + cell_exit(grid, c, p, -u))
    x, s = np.append(chi.ravel(), 1e30), np.append(src.ravel(), 0.0)
    into = follow(grid, x, s, p + back[:, None]*u, u, np.arange(len(p)),
                  np.ones(len(p)), np.zeros(len(p)), ds, smax)
    f = -np.expm1(-tau)/np.maximum(tau, 1e-300)       # (the mean of e^-tau over the chord)
    return (s[c] + (into - s[c])*f).reshape(-1, ndir).mean(1)


@kept
def cell_light(grid, chi, src, q, smax, k=10, ndir=1600, nsub=24, seed=0):
    """the exact light's cell means in cells q of any opacity, the light they absorb in
    their skin included.  A point even in the cell and a direction even on the sphere pick
    a chord through the cell in proportion to its length L; the mean of I along the chord
    is S + (I_in - S) (1 - e^-tau)/tau, tau = chi L, in closed form, I_in the exact light
    where the chord enters (follow).  So the skin is resolved at any tau: an opaque cell
    holds S + (light onto it)/(chi V).  (trace_mean's steps of 1/12 cell pass over a skin
    of 1/375 cell.)  k, ndir, nsub, seed as trace_mean's; the graze clump's mean at the
    defaults: 1.523, 1.531, 1.534e-3 of the thin cells' for three seeds, 1/10 of it at ten
    times the opacity"""
    q = np.asarray(q)
    p, own = cell_points(grid, q, k, 7 + seed)
    per = max(1, min(200_000//ndir, -(-len(p)//8)))
    _TM.update(a=(grid, chi, src, q, p, own, smax, ndir, nsub, per, seed))
    jobs = range(0, len(p), per)
    if TRACE_PROCS > 1 and len(jobs) > 1:
        with mp.get_context('fork').Pool(min(TRACE_PROCS, len(jobs))) as pool:
            v = np.concatenate(pool.map(_cl_chunk, jobs))
    else:
        v = np.concatenate([_cl_chunk(a) for a in jobs])
    n = np.bincount(own, minlength=len(q))
    if not np.all(n > 0):
        raise ValueError('cell_light: a cell without points (k too small)')
    return np.bincount(own, v, len(q))/n


def graze_ref(grid, chi, src, q, dark, k=0, ndir=400, seed=0):
    """graze's exact cell means over the cells q: trace_mean, and again with 8 x the
    points (twice the strata along each axis) in the darkest cells (dark), whose light
    changes most across the cell (the shadow's edge)"""
    ref = trace_mean(grid, chi, src, q, PATH, k, ndir, seed=seed)
    if dark.any():
        kd = 2*(k or (3 if grid.g == 'cart' else 6))
        ref[dark] = trace_mean(grid, chi, src, q[dark], PATH, kd, ndir, seed=seed + 100)
    return ref

CL = 1.0e3         # the deck's speed of light
PATH = 2.0         # longest ray followed (c x the end time)
STEADY = PATH/CL   # 3.3 crossings of the shell


def objects(c, g, tag, over, n, sph, steps, t_end=STEADY):
    """one run of geo_objects on geometry g: (Grid, E, chi, source) at t_end."""
    o = dict(geo_keys(g, n), **{'problem/cyl_n': len(sph), 'time/tlim': t_end,
                                'time/dt_fixed': t_end/steps})
    for q, s in enumerate(sph):
        o.update(sphere_keys(q, *s))
    o.update(over)
    d = c.run('geo_objects.athinput', tag, o)
    v, h = vett.last_bin(d, 'vet'), vett.last_bin(d, 'hydro_w')
    return (Grid(g, n), v['vet_e'], h['dens']*KAPPA,
            (h['eint']/1.5/h['dens'])**4, d)


def sample(grid, chi, centre, dmin, dmax, npt, seed=5):
    """npt thin cells between dmin and dmax from centre (all of them if there are fewer);
    the volume weights."""
    d = np.sqrt(((grid.x - centre)**2).sum(-1)).ravel()
    q = np.nonzero((d > dmin) & (d < dmax) & (chi.ravel() < 1e-3))[0]
    if len(q) > npt:
        q = np.sort(np.random.default_rng(seed).choice(q, npt, replace=False))
    return q, np.broadcast_to(grid.vol, grid.x.shape[:-1]).ravel()[q]


def frame(g, x):
    """the unit vectors of the cells' x1, x2, x3 directions at the point x (cs: on the
    panel whose centre is nearest; its x2, x3 are 90 deg apart at CENTRE's row)"""
    if g == 'cart':
        return np.eye(3)
    r = x/np.sqrt((x**2).sum())
    e3 = np.cross([0.0, 0.0, 1.0], r)
    e3 /= np.sqrt((e3**2).sum())
    return np.stack([r, np.cross(e3, r), e3])


def pattern(g, x, centre):
    """masks of the points x seen from centre along x1 (front), along x2 or x3 (side),
    between them (diag): within 25 deg of the axis, more than 35 deg from every axis"""
    d = (x - centre) @ frame(g, centre).T
    d = np.abs(d)/np.sqrt((d**2).sum(1))[:, None]
    c, s = np.cos(np.radians(25.0)), np.cos(np.radians(35.0))
    return {'front': d[:, 0] > c, 'side': d[:, 1:].max(1) > c, 'diag': d.max(1) < s}


def clump(c, g, n=16, steps=16, taus=(0.5, 1.0, 2.0, 20.0), over=None):
    """a glowing sphere (radius 0.11, T = 1) in near-vacuum, tau optical depths per
    (lateral) cell.  Steady E in the thin cells within 0.25 of its centre over the exact
    light of the staircase (its cell means, trace_mean): the volume sum (E, one value
    per tau), also in front of the
    sphere along x1, beside it and on the diagonals; inside: the sphere's own cells,
    against the exact light's mean over each; L1: the mean |difference|."""
    a, out = 0.11, {}
    for tau in taus:
        o = dict(VSC, **(over or {}))
        gr, e, chi, s, d_ = objects(c, g, 'tau_%g' % tau, o, n, [
            (CENTRE, a, tau*n/(0.4*PI/2), 1.0)], steps)
        q, w = sample(gr, chi, CENTRE, 0.0, 0.25, 600)
        qi = np.nonzero(chi.ravel() > 1e-3)[0]
        x = gr.x.reshape(-1, 3)
        # (the exact light's CELL MEANS, as graze's and inside's: the code's E is a
        # cell mean; the centre values were 1.3-2.3 % below them over these cells
        # (the light falls off convexly from the body), charged to the code)
        ref, y = trace_mean(gr, chi, s, q, PATH), e.ravel()[q]
        # (a cell mean as the code's E: at the surface it is ~5 % below the centre's;
        # an opaque cell's surface layer needs the finer steps)
        ri = trace_kept(gr, chi, s, gr.within(qi, 32).reshape(-1, 3), PATH, 200,
                   6 if tau < 5.0 else 24).reshape(32, -1).mean(0)
        r = {'E': (y*w).sum()/(ref*w).sum(),
             'inside': e.ravel()[qi].sum()/ri.sum(),
             'L1': (np.abs(y - ref)*w).sum()/(ref*w).sum()}
        j = rays_j(d_)
        if j is not None:
            yj = j.ravel()[q]
            r['J'] = (yj*w).sum()/(ref*w).sum()
            r['L1J'] = (np.abs(yj - ref)*w).sum()/(ref*w).sum()
            r['Jinside'] = j.ravel()[qi].sum()/ri.sum()
            for m, v in pattern(g, x[q], CENTRE).items():
                r['J' + m] = (yj*w)[v].sum()/(ref*w)[v].sum()
        for m, v in pattern(g, x[q], CENTRE).items():
            r[m] = (y*w)[v].sum()/(ref*w)[v].sum()
        for m, v in r.items():
            out.setdefault(m, []).append(round(float(v), 4))
        if tau == 2.0 and 2.0 in taus:
            # the same with the gas coupled (its heat capacity holds T): on sp the
            # solver's compiled branch of the stars (UseSphArgs), not the general one
            f = objects(c, g, 'star', dict(o, **{
                'rad_vet/gas_feedback': 'true'}), n, [
                    (CENTRE, a, tau*n/(0.4*PI/2), 1.0)], steps)[1]
            out['star'] = float(np.abs(f - e).sum()/np.abs(e).sum())
    return out


def axes(direction):
    """unit vector of the line of objects through CENTRE: along x1 of the curved meshes
    ('radial'), along theta of sp and the seam of cs ('lateral')."""
    return CENTRE/0.4 if direction == 'radial' else np.array([0.0, 0.0, 1.0])


def shadow(c, g, n=16, steps=16):
    """a glowing opaque sphere and a cold opaque one 0.18 beyond it, along x1 and along a
    lateral axis, in steady light.  shade: over the cells behind the cold
    sphere that it darkens most (exact E below half of that without it), E over the exact
    E; dark: the exact E there over that without it; L1 over all cells within 0.25 of the
    cold sphere.  sp: the full sphere (spf); spw: the 90 deg wedge, whose periodic walls
    send light back into the shade.  cart: the exact E is the cell's mean (graze_ref), as
    geo_graze and geo_clump have it: the code's E is one, and the exact means score shade
    1.245, 1.048 against the light at the centres, which only picks the cells."""
    out, g = {}, {'sp': 'spf', 'spw': 'sp'}.get(g, g)
    o, names = dict(VSC, **RAYJ), ('radial', 'lateral')
    both = {ax: [(CENTRE - 0.18*axes(ax), 0.07, 1.0e4, 1.0),
                 (CENTRE, 0.08, 1.0e4, 1.0e-3)] for ax in names}
    got = iter(c.par(*[functools.partial(objects, g=g, tag=ax + t, over=o, n=n,
                                         sph=both[ax][:k], steps=steps)
                       for ax in names for t, k in (('', 2), ('_bare', 1))]))
    for ax in names:
        e1, sph = axes(ax), both[ax]
        gr, e, chi, s, d = next(got)
        eb, db = next(got)[1::3]
        q, w = sample(gr, chi, CENTRE, 0.0, 0.25, 400)
        x = gr.x.reshape(-1, 3)[q]
        ref = trace_kept(gr, chi, s, x, PATH)
        bare = trace_kept(gr, np.where(s > 0.5, chi, 1e-10), s, x, PATH)
        dark = (ref < 0.5*bare) & (((x - CENTRE)*e1).sum(1) > 0)
        if g == 'cart':
            nd = np.zeros(len(q), bool)
            ref = graze_ref(gr, chi, s, q, dark)
            bare = graze_ref(gr, np.where(s > 0.5, chi, 1e-10), s, q, nd)
        y = e.ravel()[q]
        out['shade_' + ax] = float((y*w)[dark].sum()/(ref*w)[dark].sum())
        out['dark_' + ax] = float((ref*w)[dark].sum()/(bare*w)[dark].sum())
        out['L1_' + ax] = float((np.abs(y - ref)*w).sum()/(ref*w).sum())
        out['cells_' + ax] = int(dark.sum())
        r = lambda v, f: (float('nan') if v is None else
                          float((v.ravel()[q]*w)[dark].sum()/(f*w)[dark].sum()))
        out['Jshade_' + ax] = r(rays_j(d), ref)
        out['bareE_' + ax], out['bareJ_' + ax] = r(eb, bare), r(rays_j(db), bare)
    return out


def pole(c, g='spf', n=16, steps=16):
    """light across the polar axis of the full sphere (spf): a glowing opaque sphere and a
    cold opaque one 0.2 beyond it on a line that crosses the axis (theta = 0) at z = 0.38,
    in steady light.  shade, L1: as shadow's, within 0.25 of the cold sphere (the axis
    cells included); bare: the glowing sphere alone, its beam through the pole:
    bareE (E over the exact light in the cells it lights most, beyond the axis) and
    bareL1 (mean |difference| over the thin cells within 0.25 of the axis point), the
    beam's light kept as it crosses the pole's chart; Jshade, bareJ: the rays' J."""
    p0 = np.array([0.0, 0.0, 0.38])
    e1 = np.array([1.0, 0.0, 0.0])
    a, b = p0 - 0.12*e1, p0 + 0.08*e1
    sph = [(a, 0.07, 1.0e4, 1.0), (b, 0.08, 1.0e4, 1.0e-3)]
    o = dict(VSC, **RAYJ)
    out = {}
    gr, e, chi, s, d = objects(c, g, 'pole', o, n, sph, steps)
    eb, db = objects(c, g, 'pole_bare', o, n, sph[:1], steps)[1::3]
    q, w = sample(gr, chi, b, 0.0, 0.25, 400)
    x = gr.x.reshape(-1, 3)[q]
    ref = trace_kept(gr, chi, s, x, PATH)
    bare = trace_kept(gr, np.where(s > 0.5, chi, 1e-10), s, x, PATH)
    dark = (ref < 0.5*bare) & (((x - b)*e1).sum(1) > 0)
    y = e.ravel()[q]
    out['shade'] = float((y*w)[dark].sum()/(ref*w)[dark].sum())
    out['L1'] = float((np.abs(y - ref)*w).sum()/(ref*w).sum())
    out['cells'] = int(dark.sum())
    jr = rays_j(d)
    out['Jshade'] = (float('nan') if jr is None else
                     float((jr.ravel()[q]*w)[dark].sum()/(ref*w)[dark].sum()))
    # the bare beam: cells within 0.25 of the axis point, the far side's brightest
    sb = np.where(s > 0.5, chi, 1e-10)
    qb, wb = sample(gr, sb, p0, 0.0, 0.25, 400)
    xb = gr.x.reshape(-1, 3)[qb]
    rb = trace_kept(gr, sb, s, xb, PATH)
    yb = eb.ravel()[qb]
    far = ((xb - p0)*e1).sum(1) > 0.0
    lit = far & (rb > np.quantile(rb[far], 0.75))
    out['bareE'] = float((yb*wb)[lit].sum()/(rb*wb)[lit].sum())
    out['bareL1'] = float((np.abs(yb - rb)*wb).sum()/(rb*wb).sum())
    jb = rays_j(db)
    out['bareJ'] = (float('nan') if jb is None else
                    float((jb.ravel()[qb]*wb)[lit].sum()/(rb*wb)[lit].sum()))
    out['finite'] = bool(np.all(np.isfinite(e)) and np.all(np.isfinite(eb)))
    return out


def crossing(c, g, n=16, steps=32):
    """the light of two glowing opaque spheres crossing at right angles (one inward along
    x1, one lateral), in steady light: E over the exact sum in the cells
    within 0.12 of the crossing point (ratio), and the mean |difference| (L1).
    sp: the full sphere (spf); cs: 162 directions, as its star decks."""
    g = 'spf' if g == 'sp' else g
    sph = [(CENTRE - 0.2*axes('radial'), 0.07, 1.0e4, 1.0),
           (CENTRE - 0.2*axes('lateral'), 0.07, 1.0e4, 1.0)]
    o = {}
    gr, e, chi, s, _ = objects(c, g, 'two', o, n, sph, steps)
    q, w = sample(gr, chi, CENTRE, 0.0, 0.12, 400)
    ref = trace_kept(gr, chi, s, gr.x.reshape(-1, 3)[q], PATH)
    y = e.ravel()[q]
    return {'ratio': float((y*w).sum()/(ref*w).sum()),
            'L1': float((np.abs(y - ref)*w).sum()/(ref*w).sum())}


# geo_turn's spheres (irregular places: no cell centre at round-off from a sphere's surface)
TURNED = [(np.array([0.2831, 0.2513, 0.0617]), 0.1013, 1.0e3, 1.0),
          (np.array([0.0713, -0.1927, 0.3719]), 0.0891, 9.0, 0.6),
          (np.array([0.3377, 0.0531, 0.2411]), 0.0671, 1.0e3, 1.0e-3)]
# what the closure holds (vet_cls, vet_gdhr), for geo_light
CLOSURE = {'output%d/%s' % (q, k): x for q, v in ((5, 'vet_cls'), (6, 'vet_gdhr')) for k, x in (
    ('file_type', 'bin'), ('variable', v), ('bin_double', 'true'), ('dt', 1.0e30))}


def turn(c, g='cs', n=16, steps=8):
    """the same three spheres (glowing, half opaque, cold; no symmetry) turned by rotations
    of the cube, which take the cubed sphere's cells into each other: the turned run's
    light in the turned cell over the first run's.  J, E: the largest difference over the
    largest value; Jrel: the largest relative one of the rays' J.  Rays that treat every
    panel, edge and corner alike give round-off, whatever their error against the truth."""
    sph = TURNED
    rot = {'z90': [[0, -1, 0], [1, 0, 0], [0, 0, 1]], 'x90': [[1, 0, 0], [0, 0, -1], [0, 1, 0]],
           'd120': [[0, 0, 1], [1, 0, 0], [0, 1, 0]], 'e180': [[0, 1, 0], [1, 0, 0], [0, 0, -1]]}
    out, o = {}, dict(VSC, **RAYJ)
    gr, e, chi, _, d = objects(c, g, 'first', dict(o, **CLOSURE), n, sph, steps)
    runs = {tag: objects(c, g, tag, o, n, [(np.array(r, dtype=float) @ x, a, k, t)
                                           for x, a, k, t in sph], steps)
            for tag, r in rot.items()}
    j = rays_j(d).ravel()
    for tag, r in rot.items():
        r = np.array(r, dtype=float)
        _, f, ch, _, dt = runs[tag]
        q = gr.index(gr.x.reshape(-1, 3) @ r.T)
        y = rays_j(dt).ravel()[q]
        if len(np.unique(q)) != q.size or (ch.ravel()[q] != chi.ravel()).any():
            raise RuntimeError('geo_turn: the turned cells are not the first ones')
        out['J_' + tag] = float(np.abs(y - j).max()/np.abs(j).max())
        out['Jrel_' + tag] = float((np.abs(y - j)/np.maximum(np.abs(j), 1e-30)).max())
        out['E_' + tag] = float(np.abs(f.ravel()[q] - e.ravel()).max()/np.abs(e).max())
    return out


def light_out(c, g, n=16):
    """what vet_vsc writes is the light the solver reads: its J against the closure's own
    (vet_cls), its flux about the three face families against J (h+ + h-) (vet_gdhr; cs:
    the panel's own normals, made here; elsewhere the axes), both over the largest J.  Two
    spheres in the dark (cs: geo_turn's run), no symmetry.  lit: cells with J above 1e-3 of
    the largest.
    F_H: mean |F/c - H| over mean J in the clear cells above and beside them, reported."""
    sph, steps, o = TURNED, 8, dict(VSC, **RAYJ, **CLOSURE)
    if g != 'cs':
        sph, steps = [(CENTRE - 0.1*axes('radial'), 0.1013, 1.0e3, 1.0),
                      (CENTRE + 0.15*axes('lateral'), 0.0891, 9.0, 0.6)], 4
    gr, e, chi, _, d = objects(c, g, 'light', o, n, sph, steps)
    v, r, cl = (vett.last_bin(d, q) for q in ('vet_vsc', 'vet_gdhr', 'vet_cls'))
    j, h = v['vet_vj'], np.stack([v['vet_vh%d' % q] for q in (1, 2, 3)], -1)
    s = np.stack([r['vet_ghp%d' % q] + r['vet_ghm%d' % q] for q in (1, 2, 3)], -1)
    f = np.stack([vett.last_bin(d, 'vet')['vet_f%d' % q] for q in (1, 2, 3)], -1)/CL
    y = h
    if g == 'cs':
        t = gr.x/np.sqrt((gr.x**2).sum(-1))[..., None]
        p = np.stack([-t[..., 1], t[..., 0], 0*t[..., 0]], -1)
        p /= np.sqrt((p**2).sum(-1))[..., None]
        car = h[..., :1]*t + h[..., 1:2]*np.cross(p, t) + h[..., 2:]*p
        w = np.tan(PI/4*(2*np.arange(n + 1)/n - 1))
        # (the face xi = a lies in a plane through the centre, normal to Q_eta x (a Q_xi + Q_r))
        a, b, r0 = (PANEL[:, None, q] for q in range(3))
        nx, ny = np.cross(b, w[None, :, None]*a + r0), np.cross(w[None, :, None]*b + r0, a)
        y = [(car*t).sum(-1)]
        for m, u in ((nx, a), (ny, b)):
            m = m/np.sqrt((m**2).sum(-1))[..., None]*np.sign((m*u).sum(-1))[..., None]
            m = m[:, 1:] + m[:, :-1]
            m /= np.sqrt((m**2).sum(-1))[..., None]
            m = np.repeat(m[:, None], n, 1) if u is a else np.repeat(m[:, :, None], n, 2)
            y.append((car*m.reshape(6*n, n, 1, 3)).sum(-1))
        y = np.stack(y, -1)
    thin = np.asarray((chi < 1e-3) & (j > 1e-3*j.max()))   # (numpy below 1.23 takes a Later as a tuple)
    return {'J': float(np.abs(j - cl['cls_j']).max()/j.max()),
            'H': float(np.abs(y - j[..., None]*s).max()/j.max()),
            'lit': int(thin.sum()), 'H_max': float(np.abs(h).max()/j.max()),
            'F_H': float(np.sqrt(((f - h)**2).sum(-1))[thin].mean()/j[thin].mean())}


def time_order(c, g, n=16):
    """time order with a lateral contrast, the flux memory of thin faces
    (0 < w < 1) acting: the opaque and the half-opaque sphere switched on at t = 0,
    dt = T/8 ... T/128 on a fixed grid; successive differences of E in the thin cells."""
    out = {}
    for tag, rho in (('thick', 1.0e4), ('half', 1.0/0.11)):
        f = []
        for m in (8, 16, 32, 64, 128):
            gr, e, chi, _, _ = objects(c, g, '%s_%d' % (tag, m), {
                'rad_vet/rays_td_init': 'static'},
                n, [(CENTRE, 0.11, rho, 1.0)], m, 0.28/CL)
            f.append((e*gr.vol)[chi < 1e-3])
        d = [float(np.abs(a - b).sum()/np.abs(b).sum()) for a, b in zip(f, f[1:])]
        out['err_' + tag] = d
        out['order_' + tag] = [float(np.log2(a/b)) for a, b in zip(d, d[1:])]
    return out


# ---- light with an exact answer; the open inner wall; bitwise --------------------------
VSC = {'output3/file_type': 'bin', 'output3/variable': 'vet_vsc', 'output3/bin_double':
       'true', 'output3/dt': 1.0e30}


# the curved meshes' rays' J of the last build (vet_rayj), for E against the rays' J
RAYJ = {'output4/file_type': 'bin', 'output4/variable': 'vet_rayj', 'output4/bin_double':
        'true', 'output4/dt': 1.0e30}


def rays_jr(d):
    """the curved meshes' rays' J (vet_rayj) in the last dump of d, or None"""
    try:
        j = pool.settle(vett.last_bin(d, 'vet_rayj')['vet_rj'])
    except Exception:
        return None
    return j if np.abs(j).max() > 0.0 else None


def rays_j(d):
    """the rays' J in the last vet_vsc dump of d, else that of vet_rayj where dumped, or
    None where the build writes none"""
    j = vett.last_bin(d, 'vet_vsc')['vet_vj']
    return j if np.abs(j).max() > 0.0 else rays_jr(d)


def bath_keys(g, n, r0=3.0, r1=5.0):
    """bath_uniform.athinput on geometry g: sp the full sphere, w60 a 60 deg wedge, cs"""
    o = {'mesh/nx1': n, 'meshblock/nx1': n, 'mesh/x1min': r0, 'mesh/x1max': r1}
    if g == 'w60':
        o.update({'mesh/nx2': n, 'meshblock/nx2': n, 'mesh/nx3': n, 'meshblock/nx3': n,
                  'mesh/x2min': repr(PI/3), 'mesh/x2max': repr(2*PI/3),
                  'mesh/x3max': repr(PI/3), 'mesh/ix2_bc': 'periodic',
                  'mesh/ox2_bc': 'periodic', 'mesh/use_polar_boundary': None})
    elif g == 'cs':
        for d in '23':
            o.update({'mesh/nx' + d: n, 'meshblock/nx' + d: n, 'mesh/x%smin' % d: -1.0,
                      'mesh/x%smax' % d: 1.0, 'mesh/ix%s_bc' % d: 'panel',
                      'mesh/ox%s_bc' % d: 'panel'})
        o.update({'mesh/use_spherical_polar': None, 'mesh/use_polar_boundary': None,
                  'mesh/use_cubed_sphere': 'true'})
    return dict(o, **VSC)


def lay_book(d, last):
    """dbg_lay_book's lines of run d.  lay_book: at the 2:1 interface the largest difference
    between the rays' energy flux through a coarse face from the coarse cell's own sums and
    the area mean of its fine sub-faces', before it takes that mean, over the largest flux
    (LAYBOOK; ray_fvc FVCLAY); the last build's, else the largest of cycle 0's builds.
    lay_row: what is left between the two sides in the energy row's flux (LAYROW), for
    information.  No line: inf, a FAIL."""
    log = open(os.path.join(d, 'run.log'), errors='replace').read()
    rx = re.findall(r'^(?:FVCLAY|LAYBOOK) cycle (\d+) .* max \|FX\| (\S+) rel (\S+)', log,
                    re.M)
    # (a build with no light at the interface has nothing to compare: no number)
    rx = [float(e) if float(f) > 1.0e-20 else float('inf') if last else None
          for q, f, e in rx if last or q == '0']
    rx = [e for e in rx if e is not None]
    ro = [float(e) for e in re.findall(r'^LAYROW .* rel (\S+)', log, re.M)]
    return dict(lay_book=(rx[-1] if last else max(rx)) if rx else float('inf'),
                lay_row=max(ro) if ro else None)


def exact(c, g, n=16, lay=False):
    """light with an exact answer (sp: a 60 deg wedge; spf: the full sphere).  uniform:
    walls and gas at E = 1, largest |E - 1|, |J - 1| and |F|/c.  vacuum: an inner sphere
    that shines with I = 1 into nothing, J = (1 - sqrt(1 - r0^2/r^2))/2, F r^2 = c r0^2/4,
    both as cell means: E_vac, J_vac, F_vac the largest difference of their means over the
    sphere from it, E_spread, J_spread, F_spread the largest spread over the sphere at one
    radius (the ray set's).  J: only from builds that write the rays' J on this grid.
    uniform_wE, uniform_wF: the uniform bath with the thin share w about 0.5 on every
    face (the blend between its end points; the cubed sphere since its half ranges and
    local-frame face sums are scaled to the isotropic half moments).
    lay: the same on 2:1 lateral layers (layer_f 2:1, the coarse layer inside, the
    interface half way out; 2 x 2 MeshBlocks across the fine layer, one across the coarse;
    a level's x1 ghost shell across the interface through ScX1Layer)."""
    out, h = {}, 'w60' if g == 'sp' else g

    def bk(g, n, r0=3.0, r1=5.0):
        return dict(bath_keys(g, n, r0, r1), **({
            'mesh/layer_f': '2:1', 'mesh/layer_x1': repr(0.5*(r0 + r1)),
            'meshblock/nx1': n//2, 'meshblock/nx2': n//2, 'meshblock/nx3': n//2,
            'mesh/layout_invariant_mode': 'tile', 'mesh/layout_tile': n//2,
            'mesh/layout_tile_x1': n//2} if lay else {}))
    # (uniform_w: see below; vacuum: a glowing core in the dark)
    r0, r1 = 1.0, 3.0
    d, dw, dv = [c.run('bath_uniform.athinput', *q) for q in (
        ('uniform', bk(h, n)),
        ('uniform_w', dict(bk(h, n), **{
            'rad_vet/closure_w_c0': -1.0, 'rad_vet/closure_w_c1': 1.0})),
        ('vacuum', dict(bk(h, n, r0, r1), **{
            'problem/gas_rho': 1.0e-8, 'problem/e_out': 1.0e-12, 'time/nlim': 40,
            'rad_vet/implicit_ebath_x1max': 0.0}, **({'rad_vet/dbg_lay_book': 'true'}
                                                    if lay else {}))))]
    v, j = vett.last_bin(d, 'vet'), rays_j(d)
    out['uniform_E'] = float(np.abs(v['vet_e'] - 1.0).max())
    out['uniform_F'] = float(max(np.abs(v['vet_f%d' % q]).max()
                                 for q in (1, 2, 3))/10.0)
    if j is not None:
        out['uniform_J'] = float(np.abs(j - 1.0).max())
    # uniform_w: the same bath with a fractional thin share on every face (closure_w_c0
    # -1, c1 1: w about 0.5): the face / cell-flux blend must be exact between its end
    # points too (at w = 0 the default bath's C1 = 0 hides it; stars have 0 < w < 1 near
    # the photosphere).  Named only here: the run with the keys of --keys otherwise
    v = vett.last_bin(dw, 'vet')
    out['uniform_wE'] = float(np.abs(v['vet_e'] - 1.0).max())
    out['uniform_wF'] = float(max(np.abs(v['vet_f%d' % q]).max()
                                  for q in (1, 2, 3))/10.0)
    v, j = vett.last_bin(dv, 'vet'), rays_j(dv)
    if lay:   # (the interface's energy booking in the steady vacuum)
        out.update(lay_book(dv, True))
    f = r0 + (r1 - r0)*np.arange(n + 1)/n
    je = np.zeros(n)                 # (16 points a cell)
    for x, w in zip(*np.polynomial.legendre.leggauss(16)):
        r = 0.5*(f[1:] + f[:-1]) + 0.5*x*(f[1:] - f[:-1])
        je += 0.5*w*r**2*0.5*(1.0 - np.sqrt(1.0 - np.minimum(r0/r, 1.0)**2))
    v3 = (f[1:]**3 - f[:-1]**3)/3.0
    je *= (f[1:] - f[:-1])/v3
    for k, y, ex in (('E', v['vet_e'], je), ('J', j, je), (
            'F', v['vet_f1'], 0.25*10.0*r0**2*(f[1:] - f[:-1])/v3)):
        if y is not None:
            out[k + '_vac'] = float(np.abs(y.mean((0, 1))/ex - 1.0).max())
            out[k + '_spread'] = float(((y.max((0, 1)) - y.min((0, 1)))/ex).max())
    out['finite'] = bool(all(np.all(np.isfinite(v)) for v in out.values()))
    return out


def pulse_cut(c, n=16, steps=24):
    """geo_pulse_sp's thick pulse on pulse_wedge's wedge with ray_cut_err = 1e-4 (all but the
    top shells below the cut) against 1e-14 (none: ray_cut_err = 0 would be the older cut by
    ray_cut_r, 13 of the 16 shells here).  cut, none: the first shell with lines; L1 of E at
    rest and carried by gas turning 2 cells about z, and drift, how far the carried pattern
    lags the other's, in cells.  It sees a wrong pressure below the cut (P/E 1 % off: L1
    4e-4), not a wrong H there (the faces of opaque cells do not read it), nor a cut that
    is too high in gas as opaque as this (13 shells: L1 8e-5)."""
    chi = 40.0*n
    w = {'mesh/x2min': repr(PI/3), 'mesh/x2max': repr(2*PI/3), 'mesh/x3max': repr(PI/3),
         'mesh/ix2_bc': 'periodic', 'mesh/ox2_bc': 'periodic', 'mesh/nx3': n,
         'mesh/use_polar_boundary': None, 'problem/lat_l2': 0.0, 'problem/lat_l3': 1.0,
         'problem/gas_rot_axis': '0,0,1'}
    turn = 2*PI/3/n*PULSE['r0']/(PULSE['s']*PULSE['w']**2*1.5*chi)
    f = 1.0 + np.arange(n + 1)/n
    th = PI/3 + PI/3*np.arange(n + 1)/n
    v = (np.cos(th[:-1]) - np.cos(th[1:]))[None, :, None]*(f[1:]**3 - f[:-1]**3)
    e, cut = {}, {}
    for beta in (0.0, turn):
        o, _ = pulse_keys('sp', n, chi, steps, beta)
        for err in (1.0e-14, 1.0e-4):
            d = c.run('geo_pulse.athinput', '%s%g' % ('moved' if beta else 'rest', err),
                      dict(o, **dict(w, **{'rad_vet/ray_cut_err': err, 'rad_vet/verbose': 1})))
            e[beta > 0, err > 1.0e-10] = vett.last_bin(d, 'vet')['vet_e']
            log = open(os.path.join(d, 'run.log')).read()
            q = re.findall(r'ray cut cycle \d+ shell -?\d+ -> (\d+)', log)
            cut[err > 1.0e-10] = min(cut.get(err > 1.0e-10, n), int(q[-1])) if q else 0
    out = dict(cut=cut[True], none=cut[False])
    for k, m in (('rest', False), ('moved', True)):
        a, b = e[m, True], e[m, False]
        out['L1_' + k] = float((np.abs(a - b)*v).sum()/(b*v).sum())
    ph = [np.angle(np.fft.fft((e[True, y]*v).sum(axis=(1, 2)))[1]) for y in (False, True)]
    out['drift'] = float(abs(np.angle(np.exp(1j*(ph[1] - ph[0]))))*n/(2*PI))
    return out


def pulse_wedge(c, n=24, steps=48):
    """geo_pulse_sp's thick pulse (40 optical depths a cell) on a 60 deg wedge, theta and
    phi periodic (no poles).  rest: a spherical shell of light, L1 and total E against the
    diffusion equation; moved: 1 + 0.5 cos(6 phi) carried 2 cells by gas turning about z,
    L1 against the same pattern at rest, shifted.  Limits: geo_pulse_sp's."""
    chi, out = 40.0*n, {}
    w = {'mesh/x2min': repr(PI/3), 'mesh/x2max': repr(2*PI/3), 'mesh/x3max': repr(PI/3),
         'mesh/ix2_bc': 'periodic', 'mesh/ox2_bc': 'periodic', 'mesh/nx3': n,
         'mesh/use_polar_boundary': None}
    end = PULSE['s']*PULSE['w']**2*1.5*chi
    turn = 2*PI/3/n*PULSE['r0']                      # 2 cells of pi/3/n
    azi = {'problem/lat_l2': 0.0, 'problem/lat_l3': 1.0, 'problem/gas_rot_axis': '0,0,1'}

    def one(tag, beta, over):
        o, t = pulse_keys('sp', n, chi, steps, beta)
        return vett.last_bin(c.run('geo_pulse.athinput', tag, dict(o, **dict(w, **over))),
                             'vet')['vet_e'], t
    f = 1.0 + np.arange(n + 1)/n
    th = PI/3 + PI/3*np.arange(n + 1)/n
    v = (np.cos(th[:-1]) - np.cos(th[1:]))[None, :, None]*(f[1:]**3 - f[:-1]**3)
    e, t = one('rest', 0.0, {'problem/lat_amp': 0.0})
    r = 0.75*(f[1:]**4 - f[:-1]**4)/(f[1:]**3 - f[:-1]**3)
    ex = radial_modes(r, chi, t)[0]*np.ones(e.shape)
    out['L1_rest'] = float((np.abs(e - ex)*v).sum()/(ex*v).sum())
    out['total_rest'] = float((e*v).sum()/(ex*v).sum() - 1.0)
    a = one('azi', 0.0, azi)[0]
    m = one('moved', turn/end, azi)[0]
    out['L1_moved'] = float((np.abs(m - np.roll(a, 2, 0))*v).sum()/(a*v).sum())
    out['L1_unshifted'] = float((np.abs(m - a)*v).sum()/(a*v).sum())
    return out


def front_sp(c, n=16):
    """a light front on the sp wedge: geo_exact's shining sphere (I = 1 at r0 = 1) switched
    on at t = 0 in a dark, empty shell to r = 3 (rays_td_init = local), c t = 1 in steps of
    one cell: exact J, H from the directions whose path from the sphere is shorter than
    c t.  energy: the total against the exact one - 1; half: the radius where E falls below
    half of the settled light, in cells from the exact one; L1: sum r^2 |E - J|/sum r^2 J;
    ahead: the share of E beyond c t; ledger-free (the suite's conservation tests)."""
    r0, r1 = 1.0, 3.0
    d = c.run('bath_uniform.athinput', 'front', dict(bath_keys('w60', n, r0, r1), **{
        'problem/gas_rho': 1.0e-8, 'problem/e_out': 1.0e-12, 'time/nlim': 1000,
        'rad_vet/implicit_ebath_x1max': 0.0, 'rad_vet/rays_td_init': 'local',
        'time/tlim': 0.1, 'time/dt_fixed': 0.1*(16/n)/8}))
    v = vett.last_bin(d, 'vet')
    f = r0 + (r1 - r0)*np.arange(n + 1)/n
    m, wm = np.polynomial.legendre.leggauss(400)

    def cell(ct):
        num = np.zeros(n)
        for x, w in zip(*np.polynomial.legendre.leggauss(16)):
            r = 0.5*(f[1:] + f[:-1]) + 0.5*x*(f[1:] - f[:-1])
            lo = np.sqrt(1.0 - (r0/r)**2)            # (the cone of the sphere)
            mu = lo[:, None] + (1.0 - lo[:, None])*0.5*(1.0 + m)
            s = r[:, None]*mu - np.sqrt(np.maximum(r0**2 - r[:, None]**2*(1 - mu**2), 0))
            num += 0.5*w*r**2*(0.25*(1.0 - lo)*((s < ct)*wm).sum(1))
        return num*(f[1:] - f[:-1])/((f[1:]**3 - f[:-1]**3)/3.0)
    ex, full = cell(1.0), cell(1e9)
    e, vol = v['vet_e'].mean((0, 1)), f[1:]**3 - f[:-1]**3

    def half(y):
        q, x = y/full, 0.5*(f[1:] + f[:-1])
        i = int(np.nonzero(q > 0.5)[0].max())
        return (x[i] + (q[i] - 0.5)/(q[i] - q[i+1])*(x[1] - x[0]))/(x[1] - x[0])
    out = {'energy': abs(float((e*vol).sum()/(ex*vol).sum() - 1)),
           'half': abs(float(half(e) - half(ex))),
           'L1': float((np.abs(e - ex)*vol).sum()/(ex*vol).sum()),
           'ahead': float((e*vol)[f[:-1] >= 2.0].sum()/(e*vol).sum()),
           'least': float(v['vet_e'].min()), 't': float(v['time'])}
    print('front E   ' + ' '.join('%.4f' % x for x in e))
    print('front ref ' + ' '.join('%.4f' % x for x in ex))
    out['finite'] = bool(np.all(np.isfinite(v['vet_e'])))
    return out


def doppler_sp(c, n=16):
    """thin moving gas on the sp wedge: an absorber (chi = 1, a T^4 = 1, optical depth 2)
    that turns rigidly about z, v/c = 0.1 at r1 = 5, between dark walls, run to steady
    light; the reference follows the rays back with chi Gamma and S Gamma^-4 (Gamma =
    gamma (1 - n.beta)) through the wedge's periodic walls (theta_wrap).  L1 differences
    of E, F_r and F_phi (shell and theta rows, means over phi); static: the same at rest
    (its F_phi in units of the moving one's)."""
    r0, r1, cl = 3.0, 5.0, 10.0
    th = PI/3 + PI/3*np.arange(n + 1)/n
    f = r0 + (r1 - r0)*np.arange(n + 1)/n
    rng = np.random.default_rng(11)
    npt, nd, ns = 8, 1500, 6

    def ref(om):
        i, j = [q.ravel() for q in np.meshgrid(np.arange(n), np.arange(n), indexing='ij')]
        J, Hr, Hp = np.zeros(n*n), np.zeros(n*n), np.zeros(n*n)
        for q in range(npt):
            r = (f[i]**3 + rng.random(n*n)*(f[i+1]**3 - f[i]**3))**(1/3)
            ct = np.cos(th[j]) + rng.random(n*n)*(np.cos(th[j+1]) - np.cos(th[j]))
            st = np.sqrt(1 - ct**2)
            pt = np.stack([r*st, 0*r, r*ct], 1)
            u0 = directions(nd, 100 + q)
            own = np.repeat(np.arange(n*n), nd)
            p, w0 = np.repeat(pt, nd, 0), np.tile(u0, (n*n, 1))
            hr, hp = (w0*p).sum(1)/np.repeat(r, nd), w0[:, 1].copy()
            u, ds, tau, L = -w0, (r1 - r0)/n/ns, np.zeros(len(p)), np.zeros(len(p))
            live = np.arange(len(p))
            pp, uu = p + 0.5*ds*u, u.copy()
            for _ in range(int(2.2*r1/ds)):
                theta_wrap(pp, uu, PI/3, 2*PI/3)
                rr = np.sqrt((pp**2).sum(1))
                ok = (rr > r0) & (rr < r1)
                live, pp, uu = live[ok], pp[ok], uu[ok]
                if not len(live):
                    break
                bx, by = -om*pp[:, 1]/cl, om*pp[:, 0]/cl
                g = (1 + uu[:, 0]*bx + uu[:, 1]*by)/np.sqrt(1 - bx**2 - by**2)  # (n = -u)
                L[live] += np.exp(-tau[live])*(-np.expm1(-g*ds))/g**4
                tau[live] += g*ds
                pp = pp + ds*uu
            J += np.bincount(own, L, n*n)/nd/npt
            Hr += np.bincount(own, L*hr, n*n)/nd/npt
            Hp += np.bincount(own, L*hp, n*n)/nd/npt
        return [x.reshape(n, n) for x in (J, cl*Hr, cl*Hp)]
    vol = np.outer(f[1:]**3 - f[:-1]**3, np.cos(th[:-1]) - np.cos(th[1:]))
    out, d1 = {}, lambda a, b, s: float((np.abs(a - b)*vol).sum()/(np.abs(s)*vol).sum())
    ds = c.runs([('bath_uniform.athinput', tag, dict(bath_keys('w60', n, r0, r1), **{
        'problem/gas_rho': 1.0e6, 'rad_vet/kappa_p': 1.0e-6, 'rad_vet/kappa_s': 0.0,
        'rad_vet/gas_feedback': 'true', 'problem/gas_rot': om,
        # (the gas frozen: free to move it spreads and cools, a T^4 falls 4 % in 20 steps)
        'time/evolution': 'kinematic', 'hydro/rsolver': 'advect', 'time/cfl_number': 1.0e6,
        'rad_vet/implicit_ebath_x1min': 0.0, 'rad_vet/implicit_ebath_x1max': 0.0,
        'time/nlim': 20, 'time/dt_fixed': 0.2}), {})
        for tag, om in (('rest', 0.0), ('moving', 0.2))])
    sc = ref(0.2)
    for tag, d, rf in (('rest', ds[0], ref(0.0)), ('moving', ds[1], sc)):
        v = vett.last_bin(d, 'vet')
        y = [v[k].mean(0).T for k in ('vet_e', 'vet_f1', 'vet_f3')]
        for k, a, b, s in zip(('E', 'Fr', 'Fphi'), y, rf, sc):
            out['%s_%s' % (tag, k)] = d1(a, b, s)
        out['%s_t' % tag] = float(v['time'])
        out['%s_mid_Fphi' % tag] = [float(y[2][n//2, n//2]), float(rf[2][n//2, n//2])]
    out['finite'] = bool(all(np.all(np.isfinite(x)) for x in out.values()))
    return out


def held(chi0, kap, n, r0, r1, steps, dt, **o):
    """gas held in place (rho, v, T) on the 60 deg wedge, chi0 = kap rho at r0, c = 1"""
    out = bath_keys('w60', n, r0, r1)
    for k in ('mesh/nx2', 'mesh/nx3', 'meshblock/nx2', 'meshblock/nx3'):
        out[k] = 16
    out.update(TIGHT)
    out.update({'time/evolution': 'kinematic', 'time/kinematic_momentum': 'hold',
                'hydro/rsolver': 'advect', 'time/cfl_number': 1.0e6, 'time/nlim': steps,
                'time/dt_fixed': dt, 'rad_vet/c_light': 1.0, 'problem/gas_rho': chi0/kap,
                'rad_vet/kappa_p': 0.0, 'rad_vet/kappa_s': 0.0, 'output1/dcycle': steps,
                'rad_vet/gas_feedback': 'true', 'rad_vet/rays_td_init': 'static',
                'rad_vet/implicit_cfl': -1.0})
    for q, v in enumerate(('hydro_w', 'vet_vet', 'vet_face')):
        out.update({'output%d/file_type' % (q + 4): 'bin', 'output%d/variable' % (q + 4): v,
                    'output%d/bin_double' % (q + 4): 'true', 'output%d/dt' % (q + 4): 0.0,
                    'output%d/dcycle' % (q + 4): max(steps - 1, 1) if q == 0 else steps})
    return dict(out, **o)


def shells(d, var, *names):
    """shell means of the last dump"""
    v = vett.last_bin(d, var)
    return [v[k].mean((0, 1)) for k in names]


def cell_mean(f, r, y):
    """volume means over the cells f of y given at the radii r (a whole number a cell)"""
    n = len(f) - 1
    m = (len(r) - 1)//n
    w = r**2*y
    return np.array([(0.5*(w[i*m+1:(i+1)*m+1] + w[i*m:(i+1)*m])*np.diff(
        r[i*m:(i+1)*m+1])).sum() for i in range(n)])/((f[1:]**3 - f[:-1]**3)/3.0)


def flux_trans(c, n=96):
    """from diffusion to free streaming in one static shell, chi falling as exp(-12 r):
    a cell's optical depth 100 -> 6e-4, the scale height's 800 -> 5e-3.  scat: scattering
    only, the flux given below; abs, eps01: S given, absorbed share 1 and 0.1.  Largest
    errors over ALL shells of E, F r^2 (relative; scat only: with S given the exact flux is
    about 0 in the first shell, F/(cE) judges it), f = P/E and F/(cE) (absolute) against
    transfer1d.static."""
    kap, chi0 = 1.0e-9, 9600.0
    f = 1.0 + np.arange(n + 1)/n
    r = np.linspace(1.0, 2.0, 12*n + 1)
    chi, b = chi0*np.exp(-12.0*(r - 1.0)), 1.0e-3 + np.exp(-((r - 1.0)/0.25)**2)
    out, sp = {}, []
    wall = {'rad_vet/implicit_ebath_x1min': float(b[0]), 'rad_vet/implicit_ebath_x1max': 0.0}
    prof = {'problem/rho_exp': 1.0/12.0, 'problem/e_out': 1.0e-3, 'problem/e_amp': 1.0,
            'problem/r0': 1.0, 'problem/width': 0.25}
    for tag, eps in (('scat', 0.0), ('abs', 1.0), ('eps01', 0.1)):
        o = held(chi0, kap, n, 1.0, 2.0, 16, 1.0e4 if eps == 0 else 100.0, **dict(prof, **wall))
        o.update({'rad_vet/kappa_p': eps*kap, 'rad_vet/kappa_s': (1.0 - eps)*kap,
                  'rad_vet/ray_lc_ang': 0.3})   # (thin shells: read by ray_lc only)
        if eps == 0.0:
            o.update({'rad_vet/implicit_bc_x1min': 'flux', 'rad_vet/implicit_flux_x1min':
                      1.0e-3, 'rad_vet/implicit_ebath_x1min': None, 'problem/gas_teq': 'false',
                      'problem/gas_temp': 1.0e-6})
        sp.append(('bath_uniform.athinput', tag, o, {}))
    ds = c.runs(sp)
    for d, (_, tag, _, _), eps in zip(ds, sp, (0.0, 1.0, 0.1)):
        j, h, k = transfer1d.static(r, chi, eps, b, 1.0e-3, lambda m: b[0] + 0*m)[:3]
        j, h, k = [cell_mean(f, r, y) for y in (j, h, k)]
        e, = shells(d, 'vet', 'vet_e')
        d11, = shells(d, 'vet_vet', 'vet_d11')
        lo, hi, p1 = shells(d, 'vet_face', 'vet_fx1', 'vet_fx1o', 'vet_ex1')
        rm = 0.5*(f[1:] + f[:-1])
        hc = 0.5*(lo*f[:-1]**2 + hi*f[1:]**2)/rm**2
        hx = h
        if eps == 0.0:
            hx = 1.0e-3/rm**2
        er = {'E': np.abs(e/j - 1), 'F': np.abs(hc/hx - 1), 'f': np.abs(d11 - k/j),
              'FcE': np.abs(hc/e - hx/j)}
        if eps > 0.0:        # (the exact flux is about 0 in shell 0, 6e-6 c E)
            del er['F']
        for q, x in er.items():
            out['%s_%s' % (tag, q)] = float(x.max())
            out['%s_%s_at' % (tag, q)] = int(x.argmax())
        print(tag, 'shell chi*dr  E/ref-1  F/ref-1  f fref  F/cE ref')
        for i in list(range(0, n, 6)) + [n - 1]:
            print('%3d %9.2e %9.2e %9.2e %.4f %.4f %.4f %.4f' % (
                i, chi0/n*np.exp(-12*(rm[i] - 1)), e[i]/j[i] - 1, hc[i]/hx[i] - 1, d11[i],
                k[i]/j[i], hc[i]/e[i], hx[i]/j[i]))
    return out


def flux_advect(c, n=32, taus=(1.0, 30.0, 1000.0), betas=(0.0, 1e-4, 1e-3, 1e-2)):
    """gas at constant v_r = beta c through a gradient of S (absorption, chi dr = tau):
    L1 errors over the shells r = 3.5 .. 4.5 of E, of the lab flux and of the force on the
    gas (chi F0/c with F0 the comoving flux: the small difference of the lab flux and
    4/3 v E), taken from the gas's momentum gain in the last step (its inertia is huge),
    against transfer1d (tau 1: along the lines; else the series in 1/chi)."""
    kap = 1.0e-8
    f = 3.0 + 2.0*np.arange(n + 1)/n

    def s0(r):
        return 0.05 + np.exp(-((r - 3.0)/1.5)**2)
    sp, out = [], {}
    for t in taus:
        for b in betas:
            o = held(t*n/2.0, kap, n, 3.0, 5.0, 6, 0.1, **{
                'time/kinematic_momentum': 'velocity',
                'rad_vet/kappa_p': kap, 'problem/e_out': 0.05, 'problem/e_amp': 1.0,
                'problem/r0': 3.0, 'problem/width': 1.5,
                'rad_vet/implicit_ebath_x1min': 1.05, 'rad_vet/implicit_ebath_x1max': 0.0})
            if b:
                o['problem/gas_vr0'] = b
            sp.append(('bath_uniform.athinput', 't%g_b%g' % (t, b), o, {}))
    ds = c.runs(sp)
    r = np.linspace(3.0, 5.0, 50*n + 1)
    q = slice(n//4, 3*n//4)
    for d, (_, tag, o, _) in zip(ds, sp):
        t, b = [float(x[1:]) for x in tag.split('_')]
        chi = t*n/2.0
        w = [vett.read_bin(p) for p in vett.bins(d) if '.hydro_w.' in p]
        w = sorted(w, key=lambda y: y['cycle'])
        # (kinematic gas thins by 2 v t/r and keeps its energy: S as the gas has it)
        rc = 0.5*(f[1:] + f[:-1])
        hot = [(y['eint']/y['dens']).mean((0, 1))**4 for y in (w[0], w[-1])]
        fac = np.polyfit(rc - 4.0, hot[1]/hot[0], 3)

        def s(r):
            return s0(r)*np.polyval(fac, r - 4.0)
        if t < 5.0:
            m = transfer1d.rays(r, chi + 0*r, s(r), b, lambda mu: s0(3.0) + 0*mu)
            j, g = cell_mean(f, r, m[0])[q], cell_mean(f, r, m[3])[q]
            h = cell_mean(f, r, m[1])[q]
        else:
            x = np.linspace(f[n//4], f[3*n//4], 50*(n//2) + 1)
            jx, hx, gx = transfer1d.thick(x, chi, s, b)
            g0 = f[n//4:3*n//4+1]
            j, g, h = cell_mean(g0, x, jx), cell_mean(g0, x, gx), cell_mean(g0, x, hx)
        e, fl = shells(d, 'vet', 'vet_e', 'vet_f1')
        w = [y for y in w if y['cycle'] >= 5][-2:]
        rho = chi/kap
        force = ((w[1]['velx'] - w[0]['velx']).mean((0, 1))*rho/(w[1]['time'] - w[0]['time']))
        er = [float(np.abs(a - x).sum()/np.abs(x).sum()) for a, x in (
            (e[q], j), (fl[q], h), (force[q], g))]
        for k, x in zip(('E', 'F', 'force'), er):
            out['%s_%s' % (tag, k)] = x
        i = n//4
        print('%-12s E %.2e F %.2e force %.2e | mid: force/exact %.4f  F0/cE exact %.2e '
              'F/cE exact %.2e run %.2e' % (tag, *er, force[q][i]/g[i], g[i]/chi/j[i],
                                            h[i]/j[i], fl[q][i]/e[q][i]))
    return out


MC = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ref', 'flux_pulse_mc.npz')


def pulse_deck(chi0, kap, n, steps, dt, **o):
    """a pulse of light at r = 1.4 in gas whose chi falls as exp(-(r - 1)/0.2), r 1-3"""
    return held(chi0, kap, n, 1.0, 3.0, steps, dt, **dict({
        'problem/rho_exp': 0.2, 'problem/e_out': 1.0e-4, 'problem/e_amp': 1.0,
        'problem/r0': 1.4, 'problem/width': 0.1, 'rad_vet/implicit_bc_x1min': 'flux',
        'rad_vet/implicit_flux_x1min': 0.0, 'rad_vet/implicit_ebath_x1min': None,
        'rad_vet/implicit_ebath_x1max': 0.0, 'rad_vet/rays_td_init': 'local',
        'output1/dcycle': max(steps//2, 1)}, **o))


def flux_pulse(c, n=64):
    """a pulse of light in gas that moves at v_r = 0.05 c with its density profile (chi dr
    = 9 at the pulse, falling as exp(-r/0.2) outward), so that it leaks from thick into thin
    gas while it is carried, c t = 12, absorbed share 1e-4, against photon packets
    (ref/flux_pulse_mc.npz: all orders in v/c) at c dt = 1, 3 and 10 cells.  total: light
    + what the gas gained (the run less its twin without the pulse); left: the light alone;
    pos (cells), width, L1: the profile; gain, work, absorb: the gas's energy, v times its
    momentum, the rest.
    (gamma = 1.01: the pressure of the heated gas would push it as well)"""
    chi0, kap, beta = 2217.0, 1.0e-4, 0.05
    f = 1.0 + 2.0*np.arange(n + 1)/n
    vol, r = (f[1:]**3 - f[:-1]**3)/3.0, 0.5*(f[1:] + f[:-1])
    z, out, sp = np.load(MC), {}, []
    for tag, steps in (('dt1', 384), ('dt3', 128), ('dt10', 38)):
        for tw in ('', '_twin'):
            o = pulse_deck(chi0, kap, n, steps, 12.0/steps, **{
                'time/evolution': 'dynamic', 'time/kinematic_momentum': None,
                'hydro/rsolver': 'hllc', 'problem/gas_teq': 'false',
                'problem/gas_temp': 1.0e-9, 'problem/gas_vr0': beta, 'hydro/gamma': 1.01,
                'problem/e_amp': 0.0 if tw else 1.0,
                'rad_vet/kappa_p': 1.0e-4*kap, 'rad_vet/kappa_s': (1.0 - 1.0e-4)*kap,
                'output4/variable': 'hydro_u', 'output4/dcycle': steps})
            sp.append(('bath_uniform.athinput', tag + tw, o, {}))
    ds = c.runs(sp)
    e0 = float(z['e0'])

    def mom(e):
        a = (e*vol).sum()
        x = (e*vol*r).sum()/a
        return a/e0, x, ((e*vol*(r - x)**2).sum()/a)**0.5
    x = z['late']                       # (per cell: E, F, P, gas energy, momentum, absorbed)
    m = mom(x[:, 0]/vol)
    gain, work = x[:, 3].sum()/e0, beta*x[:, 4].sum()/e0
    print('exact left %.4f pos %.4f width %.4f gain %.4f work %.4f' % (*m, gain, work))
    for q in range(0, len(ds), 2):
        tag, res = sp[q][1], []
        for d in ds[q:q+2]:
            w = vett.last_bin(d, 'hydro_u')
            res.append((shells(d, 'vet', 'vet_e')[0], w['ener'], w['mom1']))
        e = res[0][0] - res[1][0]
        de, dm = [((res[0][k] - res[1][k]).mean((0, 1))*vol).sum()/e0 for k in (1, 2)]
        a = mom(e)
        print('%s left %.4f pos %.4f width %.4f gain %.4f work %.4f' % (tag, *a, de, beta*dm))
        out.update({tag + '_total': abs((a[0] + de)/(m[0] + gain) - 1), tag + '_left':
                    abs(a[0]/m[0] - 1), tag + '_pos': abs(a[1] - m[1])*n/2.0,
                    tag + '_width': abs(a[2]/m[2] - 1), tag + '_gain': abs(de/gain - 1),
                    tag + '_work': abs(beta*dm/work - 1),
                    tag + '_absorb': abs((de - beta*dm)/(gain - work) - 1),
                    tag + '_L1': np.abs(e*vol - x[:, 0]).sum()/x[:, 0].sum()})
    return {k: float(v) for k, v in out.items()}


def moving_drag(c, n=64, beta=0.3, cases=('x', 'skew', 'rest')):
    """a round pulse of light in thick scattering gas (chi 150 over a periodic box, c = 1)
    that moves at beta c: along x1 | at 36.87 deg to it | at rest.  Exact (the random walk in
    the gas's frame, seen from the lab): the covariance of E grows at 2 c/(3 chi) (1 - n n
    beta^2), chi per lab density, so the drag on light that goes through moving gas is a
    tensor.  Growth from c t = .5 to 2 over 2 c t/(3 chi): par, perp (to v) and cross, less
    1 - beta^2, 1, 0; pos: the pulse's way over beta c t, less 1.  (The gas is heavy, 1e8,
    and keeps its velocity.)"""
    chi, sp = 150.0, []
    for tag, v in (('x', (beta, 0.0)), ('skew', (0.8*beta, 0.6*beta)), ('rest', (0.0, 0.0))):
        if tag not in cases:
            continue
        o = {'mesh/nx1': n, 'mesh/nx2': n, 'meshblock/nx1': n, 'meshblock/nx2': n,
             'time/evolution': 'dynamic', 'hydro/rsolver': 'hllc',
             'rad_vet/gas_feedback': 'true', 'rad_vet/kappa_s': 1.0e-8*chi,
             'problem/gas_rho': 1.0e8, 'problem/gas_eint': 1.0, 'problem/pulse_1d': 'false',
             'problem/pulse_y0': 0.0, 'problem/pulse_width': 0.08, 'problem/gas_vx': v[0],
             'problem/gas_vy': v[1], 'time/dt_fixed': 1.0/n, 'time/tlim': 2.0,
             'output1/dt': 0.5}
        sp.append(('rad_diffusion.athinput', tag, o, {}))
    out, x = {}, (np.arange(n) + 0.5)/n

    def moments(d, k, v):   # (about the exact centre, on the periodic box)
        e = vett.read_bin(vett.bins(d, 'vet')[k])['vet_e'][0]
        k *= 0.5
        e = e - e.min()
        q = [(x - 0.5 - v[a]*k + 0.5) % 1.0 - 0.5 for a in (0, 1)]
        m, s = (q[0][None, :], q[1][:, None]), e.sum()
        p = [(e*a).sum()/s for a in m]
        c2 = [[(e*(m[a] - p[a])*(m[b] - p[b])).sum()/s for a in (0, 1)] for b in (0, 1)]
        return np.array(p), np.array(c2)
    for (_, tag, o, _), d in zip(sp, c.runs(sp)):
        v = np.array([o['problem/gas_vx'], o['problem/gas_vy']])
        (_, c1), (p3, c3) = moments(d, 1, v), moments(d, 4, v)
        g, b2 = (c3 - c1)/(2.0*1.5/(3.0*chi)), float(v @ v)
        u = v/beta if b2 > 0 else np.array([1.0, 0.0])
        w = np.array([-u[1], u[0]])
        print('%-5s growth par %.5f (%.5f) perp %.5f (1) cross %.5f (0) shift %s' % (
            tag, u @ g @ u, 1.0 - b2, w @ g @ w, u @ g @ w, np.round(p3, 5)))
        out.update({tag + '_par': abs(u @ g @ u - 1.0 + b2), tag + '_perp':
                    abs(w @ g @ w - 1.0), tag + '_cross': abs(u @ g @ w)})
        if b2 > 0:
            out[tag + '_pos'] = np.hypot(*p3)/(2.0*beta)
    return {k: float(z) for k, z in out.items()}


def moving_drag_shell(c, g, n=64, m=16, steps=64):
    """moving_drag on sp and on the cubed sphere (g): a shell of light in gas that flows out
    at .2 c and turns at .1 r sin(theta) c, so the wind is oblique to every axis, chi 60 per
    lab density, c t = 2, against photon packets (ref/moving_drag_mc.cpp).  E, Fr, Fp: the
    largest error over the shells of the shell means of E, F_r, F_phi, over the largest of
    each; pos (1/64 of the shell), width: E's.  m: cells across 180 deg (sp), a panel (cs)."""
    o = held(60.0, 1.0e-6, n, 1.0, 3.0, steps, 2.0/steps, **{
        'rad_vet/kappa_s': 1.0e-6, 'problem/e_out': 1.0e-8, 'problem/e_amp': 1.0,
        'problem/r0': 1.7, 'problem/width': 0.1, 'problem/gas_vr0': 0.2,
        'problem/gas_rot': 0.1, 'rad_vet/rays_td_init': 'local',
        'rad_vet/implicit_bc_x1min': 'flux', 'rad_vet/implicit_flux_x1min': 0.0,
        'rad_vet/implicit_ebath_x1min': None, 'rad_vet/implicit_ebath_x1max': 0.0,
        'time/kinematic_momentum': 'velocity', 'output1/dcycle': steps})
    for k in bath_keys('w60', n, 1.0, 3.0):
        o.pop(k)
    k = {'mesh/nx2': m, 'meshblock/nx2': m, 'mesh/nx3': 2*m, 'meshblock/nx3': m}
    if g == 'cs':
        k = dict(bath_keys('cs', m, 1.0, 3.0), **{'mesh/nx3': m})
    for q in ('mesh/nx2', 'mesh/nx3', 'meshblock/nx2', 'meshblock/nx3'):
        o.pop(q, None)
    o.update(k)
    o.update({'mesh/nx1': n, 'meshblock/nx1': n, 'mesh/x1min': 1.0, 'mesh/x1max': 3.0})
    d = c.run('bath_uniform.athinput', g, o)
    y, f = vett.last_bin(d, 'vet'), 1.0 + 2.0*np.arange(n + 1)/n
    vol = (f[1:]**3 - f[:-1]**3)/3.0
    if g == 'cs':
        t = np.tan(np.pi/4.0*(2.0*(np.arange(m) + 0.5)/m - 1.0))
        a = (1.0 + t[None, :]**2)*(1.0 + t[:, None]**2)/(1.0 + t[None, :]**2 +
                                                         t[:, None]**2)**1.5
        a = np.tile(a, (6, 1))
    else:
        t = np.cos(np.pi*np.arange(m + 1)/m)
        a = np.repeat((t[:-1] - t[1:])[None, :], 2*m, 0)
    x = np.loadtxt(os.path.join(os.path.dirname(MC), 'moving_drag_mc.txt'))
    r = np.linspace(1.0, 3.0, 200001)
    e0 = (r**2*np.exp(-((r - 1.7)/0.1)**2)).sum()*(r[1] - r[0])
    h, out = n//64, {}
    e, fr, fp = [((y[k]*a[:, :, None]).sum((0, 1))/a.sum()*vol/e0).reshape(64, h).sum(1)
                 for k in ('vet_e', 'vet_f1', 'vet_f3')]
    for k, u, v in (('E', e, x[:, 0]), ('Fr', fr, x[:, 1]), ('Fp', fp, x[:, 2])):
        out[k] = float(np.abs(u - v).max()/np.abs(v).max())
    q = np.arange(64) + 0.5
    b = [(z.sum(), (z*q).sum()/z.sum()) for z in (e, x[:, 0])]
    w = [((z*(q - p)**2).sum()/s)**0.5 for z, (s, p) in zip((e, x[:, 0]), b)]
    print(g, 'left %.5f (%.5f) place %.4f (%.4f) width %.4f (%.4f) F_phi %.5f (%.5f)' % (
        b[0][0], b[1][0], b[0][1], b[1][1], w[0], w[1], fp.sum(), x[:, 2].sum()))
    out.update(left=abs(b[0][0]/b[1][0] - 1.0), pos=abs(b[0][1] - b[1][1]),
               width=abs(w[0]/w[1] - 1.0))
    return {k: float(v) for k, v in out.items()}


def flux_flash(c, n=32):
    """light-travel delay: a flash at t = 0 in a ball of width 0.1 at r = 2 in the middle of
    the wedge, empty shell r 1 - 3, c dt = one cell.  Over the outermost cells within 20 deg
    of the flash: the time by which a cell has had half of its light (to c t = 1.6, before
    the wedge's images arrive) against the exact free streaming, rms in cells of r (half)
    and the largest (halfmax); fluence: rms relative error of all the light a cell had;
    energy: the total at c t = 0.75, before any leaves.  dark: 1 if
    the same flash also runs in a shell without the steady light of 1e-4 of the flash."""
    dr, w = 2.0/n, 0.1
    o = dict(bath_keys('w60', n, 1.0, 3.0), **{
        'mesh/nx2': n, 'mesh/nx3': n, 'meshblock/nx2': n, 'meshblock/nx3': n,
        'problem/gas_rho': 1.0e-8, 'problem/e_out': 1.0e-12, 'problem/e_amp': 1.0,
        'problem/r0': 2.0, 'problem/spot_w': w, 'rad_vet/implicit_ebath_x1min': 0.0,
        'rad_vet/implicit_ebath_x1max': 0.0, 'rad_vet/rays_td_init': 'local',
        'rad_vet/c_light': 1.0, 'rad_vet/implicit_cfl': -1.0,
        'time/evolution': 'kinematic', 'time/kinematic_momentum': 'hold',
        'hydro/rsolver': 'advect', 'problem/gas_teq': 'false', 'problem/gas_temp': 1.0e-9, 'time/cfl_number': 1.0e6,
        'time/nlim': int(round(1.6/dr)), 'time/dt_fixed': dr, 'output1/dcycle': 1})
    dark = 1.0
    try:
        c.run('bath_uniform.athinput', 'dark', o, wait=True)
    except Exception as ex:                         # (the error is reported, not hidden)
        print('dark:', ex)
        dark = 0.0
    bg = 1.0e-4                                    # (a steady uniform light, taken off)
    d = c.run('bath_uniform.athinput', 'flash', dict(o, **{'problem/e_out': bg,
              'rad_vet/implicit_ebath_x1min': bg, 'rad_vet/implicit_ebath_x1max': bg}))
    v = sorted((vett.read_bin(p) for p in vett.bins(d) if '.vet.' in p),
               key=lambda y: y['cycle'])
    t = np.array([y['time'] for y in v])
    f = 1.0 + dr*np.arange(n + 1)
    th, ph = PI/3 + PI/3*(np.arange(n) + 0.5)/n, PI/3*(np.arange(n) + 0.5)/n
    vol = (f[1:]**3 - f[:-1]**3)*np.sin(th)[:, None]
    tot = np.array([((y['vet_e'] - bg)*vol).sum() for y in v])
    rm = 0.5*(f[-1] + f[-2])
    n3 = np.stack([np.sin(th)*np.cos(ph)[:, None], np.sin(th)*np.sin(ph)[:, None],
                   np.cos(th)*np.ones((n, 1))], -1)
    ctr = np.array([np.cos(PI/6), np.sin(PI/6), 0.0])
    lit = n3.dot(ctr) > np.cos(PI/9)
    x = rm*n3[lit]
    q = np.arange(40000) + 0.5                     # (directions: even on the sphere)
    mu, az = 1.0 - q/20000, q*PI*(1.0 + 5**0.5)
    om = np.stack([np.sqrt(1 - mu**2)*np.cos(az), np.sqrt(1 - mu**2)*np.sin(az), mu], -1)
    ex = np.zeros((len(t), len(x)))
    for i, ti in enumerate(t):
        for k in range(len(x)):
            y = x[k] - ti*om - 2.0*ctr
            ex[i, k] = np.exp(-(y**2).sum(1)/w**2).mean()
    e = np.array([y['vet_e'][:, :, -1][lit] - bg for y in v])

    def half(y):
        s = np.concatenate([np.zeros((1, y.shape[1])),
                            np.cumsum(0.5*(y[1:] + y[:-1])*np.diff(t)[:, None], 0)])
        return np.array([np.interp(0.5*a[-1], a, t) for a in s.T]), s[-1]
    (h, s), (hx, sx) = half(e), half(ex)
    ang = np.degrees(np.arccos(np.clip(n3[lit].dot(ctr), -1, 1)))
    print('angle  half time, exact (cells later than in front)  light/exact')
    for a in range(0, 20, 4):
        m = (ang >= a) & (ang < a + 4)
        print('%4d %8.3f %8.3f  %.4f' % (a + 2, h[m].mean()/dr, hx[m].mean()/dr,
                                         (s[m]/sx[m]).mean()))
    return {'dark': dark, 'half': float(np.sqrt(((h - hx)**2).mean())/dr),
            'halfmax': float(np.abs(h - hx).max()/dr),
            'fluence': float(np.sqrt(((s/sx - 1)**2).mean())),
            'energy': float(abs(np.interp(0.75, t, tot)/tot[0] - 1))}


SPOTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ref', 'star_spots%d.npz')
# star_spots' shells and spots: a star's thin shells (dr/r .003), cells 2 wide for 1 high,
# 12 x 12 deg; grey atmosphere, scale height 4 shells, tau 1 at the face 28 of 48
SPN, SPH, SPDR = (48, 32, 32), PI/15, 0.003
SPR, SPT, SPP = 1.0, PI/2 - PI/30, 0.0
SPSUB = 8


def spots_state(draw=0, m=1):
    """star_spots' mesh of m x SPN cells and gas: faces, atmosphere (chi at tau 1, radius,
    H), the spots' (x, y, z, width, ln of the factors on chi and S), (r, theta, phi) of the
    spots, the cells' coordinates, tau and chi, S at their centres.  Wide spots: e-fold 2.8
    cells to the side and 6 shells; small: .7 cell, 1.5 shells.  draw 1: the same spots
    moved by fractions of a cell, so that other lines meet them (the lines themselves are
    the same in every phi cell).
    draws 2, 3: the same two places, as harsh as an evolved m35's photosphere: H 2 shells
    (4 in draws 0, 1), S x 16 for x 4, chi x 100 for x 10"""
    harsh, draw = draw > 1, draw % 2
    hot, thick = (16.0, 100.0) if harsh else (4.0, 10.0)
    n1, n2, n3 = m*np.array(SPN)
    f = [SPR + SPDR/m*np.arange(n1 + 1), SPT + SPH/n2*np.arange(n2 + 1),
         SPP + SPH/n3*np.arange(n3 + 1)]
    h, ra = (2 if harsh else 4)*SPDR, f[0][28*m]
    da = SPH/SPN[1]
    mv = np.array([(0, 0, 0), (0.3, 1.37, 0.43)][draw])*np.array([SPDR, da, da])
    sp, at = [], []
    for j, k, w, x, s in ((8.5, 8.5, 0.018, 1.0, hot), (8.5, 23.5, 0.018, thick, 0.3),
                          (23.5, 8.5, 0.0045, 1.0, hot), (23.5, 23.5, 0.0045, thick, 0.3)):
        r, t, p = np.array([ra, SPT + j*da, SPP + k*da]) + mv
        at.append((r, t, p))
        sp.append((r*np.sin(t)*np.cos(p), r*np.sin(t)*np.sin(p), r*np.cos(t), w,
                   np.log(x), np.log(s)))
    a, b = f[0][:-1], f[0][1:]
    rv = 0.75*(b**4 - a**4)/(b**3 - a**3)
    a, b = f[1][:-1], f[1][1:]
    tv = (np.sin(b) - b*np.cos(b) - np.sin(a) + a*np.cos(a))/(np.cos(a) - np.cos(b))
    if m > 1:   # (the points of problem/cyl_atm_sub: middles)
        rv, tv = [0.5*(q[1:] + q[:-1]) for q in f[:2]]
    p, t, r = np.meshgrid(0.5*(f[2][1:] + f[2][:-1]), tv, rv, indexing='ij')
    x = np.stack([r*np.sin(t)*np.cos(p), r*np.sin(t)*np.sin(p), r*np.cos(t)], -1)
    tau = np.exp(-(r - ra)/h)
    lx, ls = np.log(tau/h), np.log(0.75*(tau + 2.0/3.0))
    for q in sp:
        g = np.exp(-((x - np.array(q[:3]))**2).sum(-1)/q[3]**2)
        lx, ls = lx + g*q[4], ls + g*q[5]
    return f, (1.0/h, ra, h), sp, at, (r, t, p), tau, np.exp(lx), np.exp(ls)


def spots_cells(draw=0):
    """spots_state with the chi and S of cells as a star's: from the volume means of rho and
    rho T over SPSUB^3 points (problem/cyl_atm_sub)"""
    *_, (r, t, _), _, chi, s = spots_state(draw, SPSUB)
    x, y = np.moveaxis(coarse(np.stack([chi, chi*s**0.25], -1), r*r*np.sin(t), SPSUB), -1, 0)
    return spots_state(draw)[:-2] + (x, (y/x)**4)


def star_spots(c, draw=0):
    """two hot spots (S x 4) and two cold clumps (chi x 10, S x .3) about tau = 1 of a
    star-like atmosphere, wide and one cell small, in steady light, against the exact
    light (ref/spots_ref.cpp: marching of rays through the analytic gas, and through the
    cells' gas constant or linear in a cell).  As in cloudy_slab a cell holds the volume
    means of rho and rho T, and the exact E is the chi-weighted mean, which is what the
    gas absorbs (S at the cells' centres is .7 to 3 % below in deep gas, and so was E).
    How light runs inside a cell is not scored: an error counts from the nearest of the
    three.  Bands in the atmosphere's tau: thin (.01-.03), top (.03-.3), photo (.3-3),
    deep (3-10).  E, Fr: mean |error| over the mean; Fs: that of the sideways flux vector
    over its own mean size.  Per spot (hot, cold, hot1, cold1: the small ones): above: E
    in the 2-8 shells over it; side: the force (chi F) away from its axis beside it at .3
    < tau < 3; both over the exact.  own_*: the same score for the light of cells
    constant inside (what the source rule alone moves).
    draws 2, 3 (star_spots_h, _hb): H 2 shells, S x 16, chi x 100 (spots_state)."""
    f, atm, sp, at, (r, t, p), tau, chi, s = spots_cells(draw)
    n1, n2, n3 = SPN
    o = {'mesh/nx1': n1, 'mesh/nx2': n2, 'mesh/nx3': n3, 'meshblock/nx1': n1,
         'meshblock/nx2': n2//2, 'meshblock/nx3': n3//2, 'time/tlim': 1.0/CL,
         'time/dt_fixed': 1.0/CL/32, 'problem/cyl_n': len(sp),
         'problem/cyl_rho_bg': repr(float(atm[0]/KAPPA)), 'problem/cyl_t_bg': 1.0,
         'problem/cyl_atm_h': repr(float(atm[2])), 'problem/cyl_atm_r': repr(float(atm[1])),
         'problem/cyl_atm_sub': SPSUB}
    for d in range(3):
        o['mesh/x%dmin' % (d + 1)] = repr(float(f[d][0]))
        o['mesh/x%dmax' % (d + 1)] = repr(float(f[d][-1]))
    for q, z in enumerate(sp):
        o.update(sphere_keys(q, z[:3], repr(float(z[3])), KAPPA*np.exp(z[4]),
                             repr(float(np.exp(z[5]/4)))))
        o['problem/cyl%d_rho' % q] = repr(float(np.exp(z[4])))
    d = c.run('geo_objects.athinput', 'd%d' % draw, o)
    v, g = vett.last_bin(d, 'vet'), vett.last_bin(d, 'hydro_w')
    ref = np.load(SPOTS % draw)['light'].astype(float)      # (rule, k, j, i, E Fr Ft Fp)
    y = np.stack([v['vet_e'], v['vet_f1']/CL, v['vet_f2']/CL, v['vet_f3']/CL], -1)
    out = {'gas': float(max(np.abs(g['dens']*KAPPA/chi - 1).max(),
                            np.abs((g['eint']/1.5/g['dens'])**4/s - 1).max())),
           'finite': int(np.isfinite(y).all())}
    out.update(spots_score(y, ref, chi, tau, (r, t, p), at, sp))
    own = spots_score(ref[0], ref[2:], chi, tau, (r, t, p), at, sp)
    out.update({'own_' + q: w for q, w in own.items()})
    for b in ('thin', 'top', 'photo', 'deep'):
        print('%-6s' % b, ' '.join('%s %.3f (own %.3f)' % (q, out[q + '_' + b],
                                   out['own_' + q + '_' + b]) for q in ('E', 'Fr', 'Fs')))
    return out


def spots_score(y, ref, chi, tau, x, at, sp):
    """star_spots' scores of the light y against the references ref (the first axis)"""
    lo, hi, mid = ref.min(0), ref.max(0), ref[-1]
    err = np.where(y > hi, y - hi, np.where(y < lo, y - lo, 0.0))
    out = {}
    for b, t0, t1 in (('thin', 0.01, 0.03), ('top', 0.03, 0.3), ('photo', 0.3, 3.0),
                      ('deep', 3.0, 10.0)):
        m = (tau > t0) & (tau < t1)
        out['E_' + b] = float(np.abs(err[m][:, 0]).mean()/mid[m][:, 0].mean())
        out['Fr_' + b] = float(np.abs(err[m][:, 1]).mean()/np.abs(mid[m][:, 1]).mean())
        out['Fs_' + b] = float(np.hypot(*err[m][:, 2:].T).mean() /
                               np.hypot(*mid[m][:, 2:].T).mean())
    for name, a, q in zip(('hot', 'cold', 'hot1', 'cold1'), at, sp):
        u, v = (x[1] - a[1])*a[0], (x[2] - a[2])*a[0]*np.sin(a[1])
        l, w = np.hypot(u, v), max(q[3], SPH/SPN[1])
        up = (l < w) & (x[0] > a[0] + q[3] + 2*SPDR) & (x[0] < a[0] + q[3] + 8*SPDR)
        bs = (l > w) & (l < 2.5*w) & (tau > 0.3) & (tau < 3.0)

        def side(z):
            return (chi*(z[..., 2]*u + z[..., 3]*v)/np.maximum(l, 1e-30))[bs].mean()
        for nm, fn in (('above_', lambda z: z[..., 0][up].mean()), ('side_', side)):
            e = np.array([fn(z) for z in ref])
            g = fn(y)
            near = min(max(g, e.min()), e.max())
            out[nm + name] = float(g/near)
    return out


CLOUDS = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ref', 'cloudy_slab.npz')
CLB = (('thin', 0.03, 0.3), ('top', 0.3, 1.0), ('photo', 1.0, 3.0), ('deep', 3.0, 10.0))


def cloudy_state(m, blobs):
    """cloudy_slab's mesh of m x (32, 16, 16) cells and gas: faces, the atmosphere (chi at
    tau 1, its radius, H), tau, chi (all of it) and B in the cells"""
    n, dr, w = [32*m, 16*m, 16*m], 0.003/m, PI/30
    f = [1.048 + dr*np.arange(n[0] + 1), PI/2 - w/2 + w/n[1]*np.arange(n[1] + 1),
         w/n[2]*np.arange(n[2] + 1)]
    h, ra = 0.006, 1.084
    a, b = f[0][:-1], f[0][1:]
    rv = 0.75*(b**4 - a**4)/(b**3 - a**3)
    a, b = f[1][:-1], f[1][1:]
    tv = (np.sin(b) - b*np.cos(b) - np.sin(a) + a*np.cos(a))/(np.cos(a) - np.cos(b))
    p, t, r = np.meshgrid(0.5*(f[2][1:] + f[2][:-1]), tv, rv, indexing='ij')
    x = np.stack([r*np.sin(t)*np.cos(p), r*np.sin(t)*np.sin(p), r*np.cos(t)], -1)
    tau = np.exp(-(r - ra)/h)
    lx = np.log(tau/h)
    for q in blobs:
        lx = lx + np.exp(-((x - q[:3])**2).sum(-1)/q[3]**2)*q[4]
    return f, (1.0/h, ra, h), tau, np.exp(lx), 0.75*(tau + 2.0/3.0)


def coarse(y, v, q):
    """volume means over q x q x q cells (the last index of y: its numbers)"""
    n = y.shape
    s = (n[0]//q, q, n[1]//q, q, n[2]//q, q)
    return (y*v[..., None]).reshape(s + (-1,)).sum((1, 3, 5)) / \
        v.reshape(s).sum((1, 3, 5))[..., None]


def cloudy_slab(c):
    """a cloudy atmosphere where light scatters 99 times of 100, gas at rest with a fixed
    temperature, against a Monte Carlo of the same gas, smooth (ref/cloudy_slab_mc.cpp:
    photon packets, no angles, no lines, no steps; its own error a cell err_mc_*).  H is two
    shells; 24 blobs 30 times denser or thinner, 1.4 cells and 3 shells wide, centres at mean
    depth .4 to 10: a cell is .7 to 10 deep at depth 3-10 (10 and 90 %), and neighbours to
    the side differ by up to 13 (97 %).  Unlike star_spots the light makes its own source.
    Runs with 32 x 16 x 16 cells (1) and twice as many each way (2), 20 steps (the light
    stands still to 1e-3 of the errors).  As in a star a cell holds the volume means of rho
    and rho T (gas: against the same from the smooth gas).  Its F_r and push are compared
    with the volume means of the smooth answer, its E with the chi-weighted mean: that is
    what the gas absorbs (without blobs the code meets it to .1 %, and the volume mean, 2 %
    lower in thick gas with chi 1.65 times larger a cell, by those 2 %).
    By mean depth (thin .03-.3, top .3-1, photo 1-3, deep 3-10):
      E_*: |error| of the mean E; col_*: rms over the columns of the error of E (what makes
      one column's push differ from the next one's); Fr_*: mean |error| of F_r over its
      mean; push_*: |error| of the sum of chi F_r, chi the cell's own, against the smooth
      gas's."""
    z = np.load(CLOUDS)
    kap, eps, runs, out = 1.0e-6, float(z['eps']), [], {}
    f, _, _, chi, s = cloudy_state(8, z['blobs'])   # (the smooth gas)
    vol = np.diff(f[2])[:, None, None]*-np.diff(np.cos(f[1]))[:, None]*np.diff(f[0]**3)
    fine = np.stack([chi, chi*s**0.25], -1)
    for m in (1, 2):
        f, atm, tau, chi, _ = cloudy_state(m, z['blobs'])
        gas = coarse(fine, vol, 8//m)
        n = chi.shape[::-1]
        o = {'mesh/nx1': n[0], 'mesh/nx2': n[1], 'mesh/nx3': n[2], 'meshblock/nx1': n[0],
             'meshblock/nx2': n[1]//2, 'meshblock/nx3': n[2]//2, 'time/tlim': 4.0/CL,
             'time/nlim': 20, 'time/dt_fixed': 4.0/CL/64, 'problem/cyl_n': len(z['blobs']),
             'problem/cyl_rho_bg': repr(float(atm[0]/kap)), 'problem/cyl_t_bg': 1.0,
             'problem/cyl_atm_h': repr(atm[2]), 'problem/cyl_atm_r': repr(atm[1]),
             'problem/cyl_atm_sub': 8//m, 'rad_vet/kappa_p': eps*kap,
             'rad_vet/kappa_e': eps*kap, 'rad_vet/kappa_f': eps*kap,
             'rad_vet/kappa_s': (1.0 - eps)*kap,
             'rad_vet/vet_scatter': 'true', 'rad_vet/implicit_ebath_x1min': repr(float(
                 0.75*(np.exp((atm[1] - f[0][0])/atm[2]) + 2.0/3.0)))}
        for d in range(3):
            o['mesh/x%dmin' % (d + 1)] = repr(float(f[d][0]))
            o['mesh/x%dmax' % (d + 1)] = repr(float(f[d][-1]))
        for q, b in enumerate(z['blobs']):
            o.update(sphere_keys(q, b[:3], repr(float(b[3])), KAPPA*np.exp(b[4]), 1.0))
            o['problem/cyl%d_rho' % q] = repr(float(np.exp(b[4])))
        runs.append((m, tau, gas, c.run('geo_objects.athinput', 'd%d' % m, o)))
    out['gas'], out['finite'] = 0.0, 1
    for m, tau, gas, d in runs:
        v, g = vett.last_bin(d, 'vet'), vett.last_bin(d, 'hydro_w')
        chi = g['dens'].astype(float)*kap
        out['gas'] = max(out['gas'], float(np.abs(chi/gas[..., 0] - 1).max()), float(
            np.abs(g['eint']/1.5*kap/gas[..., 1] - 1).max()))
        E, F = v['vet_e'].astype(float), v['vet_f1']/CL
        out['finite'] = min(out['finite'], int(np.isfinite(E*F).all()))
        _, rF, rP, rE = np.moveaxis(z['light%d' % m].astype(float), -1, 0)
        for b, t0, t1 in CLB:
            r = (tau[0, 0] > t0) & (tau[0, 0] < t1)
            e = E[..., r]/rE[..., r] - 1.0
            out['E_%s%d' % (b, m)] = float(abs((E[..., r].mean((0, 1)) /
                                                rE[..., r].mean((0, 1)) - 1.0).mean()))
            out['col_%s%d' % (b, m)] = float(e.mean(-1).std())
            out['Fr_%s%d' % (b, m)] = float(np.abs(F - rF)[..., r].mean()/rF[..., r].mean())
            out['push_%s%d' % (b, m)] = float(abs((chi*F)[..., r].sum()/rP[..., r].sum() - 1))
            out['err_mc_%s%d' % (b, m)] = float(np.sqrt((z['err%d' % m].astype(float)[
                ..., r]**2).mean()))
    return out


BREAK = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ref', 'flux_breakout.npz')


def breakout_deck(n, cells, nc=16, tend=14.0, over=None):
    """one breakout's keys: n shells, c dt = cells, nc x nc columns"""
    dr = 2.0/n
    steps = int(round(tend/(cells*dr)))
    every = max(steps//int(round(tend/0.1)), 1)
    o = pulse_deck(5000.0, 5000.0/30.0, n, steps, tend/steps, **{
        'mesh/nx2': nc, 'mesh/nx3': nc, 'meshblock/nx2': nc, 'meshblock/nx3': nc,
        'time/evolution': 'dynamic', 'time/kinematic_momentum': None,
        'hydro/rsolver': 'hllc', 'rad_vet/arad': 1.0e20, 'problem/e_out': 1.0e-6,
        'problem/r0': 1.0, 'mesh/ix1_bc': 'reflect',
        'rad_vet/ray_lc_ang': 0.3,   # (thin shells: read by ray_lc only)
        'rad_vet/kappa_p': 0.01*5000/30, 'rad_vet/kappa_s': 0.99*5000/30,
        'output1/dcycle': every, 'output4/dcycle': every, 'output6/dcycle': every})
    return dict(o, **(over or {}))


def breakout_read(d, n):
    """one breakout: t, light, gas energy, L = r^2 F at r = 3, the shock's radius"""
    dr = 2.0/n
    f = 1.0 + dr*np.arange(n + 1)
    vol, r = (f[1:]**3 - f[:-1]**3)/3.0, 0.5*(f[1:] + f[:-1])
    by = {}
    for p in vett.bins(d):
        y = vett.read_bin(p)
        by.setdefault(y['cycle'], {}).update({k: (z.mean((0, 1)) if getattr(z, 'ndim', 0) == 3
                                                  else z) for k, z in y.items()})
    out = []
    for k in sorted(by):
        y = by[k]
        if 'vet_e' not in y or 'dens' not in y:
            continue
        g = y['eint'] + 0.5*y['dens']*y['velx']**2
        s = y['velx']                              # (the front: v falls to half its maximum)
        m = int(np.nonzero(s > 0.5*s.max())[0].max()) if s.max() > 1e-6 else 0
        m = min(m, n - 2)
        xs = r[m] + dr*(s[m] - 0.5*s.max())/max(s[m] - s[m+1], 1e-30)
        out.append((y['time'], (y['vet_e']*vol).sum(), (g*vol).sum(),
                    9.0*y['vet_fx1o'][-1], xs, s.max(),
                    9.0*s[-1]*(g[-1] + (2.0/3.0)*y['eint'][-1])))   # (gas energy leaving)
    return np.array(out).T


def breakout_ref(c, n=512, cells=0.5):
    """the reference run of flux_breakout (15 min): ref.npz in the work directory"""
    x = breakout_read(c.run('bath_uniform.athinput', 'ref', breakout_deck(n, cells)), n)
    np.savez(os.path.join(os.path.dirname(c.dir), 'ref.npz'), x=x)
    return {'peak_t': flash(x[0], x[3])[0]}


def flash(t, lum):
    """time of the peak, its height, the width at half height"""
    i = int(np.argmax(lum))
    a, b = lum[:i+1], lum[i:]
    h = 0.5*lum[i]
    lo = np.interp(h, a, t[:i+1]) if a[0] < h else t[0]
    hi = np.interp(-h, -b, t[i:]) if b[-1] < h else np.nan
    return t[i], lum[i], hi - lo


def flux_breakout(c, n=256, cells=(1, 3)):
    """a radiation-dominated shock (v ~ 0.1 c) runs down rho ~ exp(-r/0.2) from optical
    depth 1000 into thin gas, r 1 - 3, c t = 14: total energy, the shock's radius and speed
    before breakout, the time, height and width of the flash at r = 3, all the light that
    left, against ref/flux_breakout.npz: an own 1-D solver with the same equations, 2000
    shells (ref/make_breakout_ref.py).  At c dt = 3 cells the light that left is judged by
    ratio, its miss on n/2 shells over that on n: the miss is the grid's, .052, .020, .010
    on 128, 256, 512 shells (512: 7 min on an H200)."""
    out, z = {}, np.load(BREAK) if os.path.exists(BREAK) else None
    ds = c.runs([('bath_uniform.athinput', 'dt%d%s' % (q, '' if a == n else '_half'),
                  breakout_deck(a, q, 4 if q == 1 or a < n else 16), {})
                 for a, q in [(n, q) for q in cells] + [(n//2, cells[-1])]])
    dh = ds.pop()   # (4 x 4 columns: 16 x 16's to .1 %)
    for q, d in zip(cells, ds):
        x = breakout_read(d, n)
        t, el, eg, lum, xs, vm, go = x
        gone = np.concatenate([[0.0], np.cumsum(0.5*(go[1:] + go[:-1])*np.diff(t))])
        left = np.concatenate([[0.0], np.cumsum(0.5*(lum[1:] + lum[:-1])*np.diff(t))])
        k = 'dt%d_' % q
        out[k + 'total'] = float(np.abs((el + eg + left + gone)/(el[0] + eg[0]) - 1).max())
        pk = flash(t, lum)
        print(k, 'peak t %.3f L %.4e width %.3f left %.4e of %.4e' % (*pk, left[-1], el[0]))
        print(k, 'shock r at t = 1..8', ' '.join('%.3f' % np.interp(a, t, xs)
                                                for a in range(1, 9)))
        if z is None:
            np.savez(os.path.join(c.dir, k + 'run.npz'), x=x)
            continue
        y = z['x']
        py = flash(y[0], y[3])
        ly = np.interp(t[-1], y[0], np.concatenate([[0.0], np.cumsum(
            0.5*(y[3][1:] + y[3][:-1])*np.diff(y[0]))]))
        ts = np.interp([1.4, 1.6, 1.8], y[4][y[0] < py[0]], y[0][y[0] < py[0]])
        rs = np.interp(ts, t, xs)
        out.update({k + 'shock_r': float(np.abs(rs/np.array([1.4, 1.6, 1.8]) - 1).max()),
                    k + 'shock_v': float(abs((rs[2] - rs[0])/0.4 - 1)),
                    k + 'peak_t': float(abs(pk[0] - py[0])), k + 'peak_L':
                    float(abs(pk[1]/py[1] - 1)), k + 'width': float(abs(pk[2]/py[2] - 1)),
                    k + 'left': float(abs(left[-1]/ly - 1))})
        if q == cells[-1]:
            t, lum = (breakout_read(dh, n//2)[a] for a in (0, 3))
            half = np.sum(0.5*(lum[1:] + lum[:-1])*np.diff(t))/ly - 1
            out[k + 'ratio'] = float(abs(half)/max(out[k + 'left'], 1e-9))
    return out


def flux_heat(c, n=64):
    """the same pulse without motion in gas that absorbs and holds 100 times the light's
    energy where it starts (LTE; the light leaks as slowly as from a star), c t = 107 at
    c dt = 285, 28 and 3 cells.  L1 of E against the run at 3 cells with the lines' time
    term (--keys' ray_lc_old named here)."""
    f = 1.0 + 2.0*np.arange(n + 1)/n
    vol = (f[1:]**3 - f[:-1]**3)/3.0
    # (heavy gas, its T low by as much: the light cannot push it to v ~ c)
    chi0, rho0 = 2217.0, 66.7e4*np.exp(2.0)
    sp = []
    for old in (0, 3):
        for cells, steps in ((3, 1140), (28, 122), (285, 12)):
            o = pulse_deck(chi0, chi0/rho0, n, steps, 12*285*2.0/n/steps, **{
                'rad_vet/kappa_p': chi0/rho0, 'problem/e_out': 1.0e-2,
                'rad_vet/arad': 1.0e16, 'rad_vet/ray_lc_old': old})
            sp.append(('bath_uniform.athinput', 'o%s_%d' % (old, cells), o, {}))
    ds = c.runs(sp, 2)
    es = {q[1]: shells(d, 'vet', 'vet_e')[0] for d, q in zip(ds, sp)}
    ref, out = es['o3_3'], {}
    for k, e in es.items():
        out['L1_' + k] = float((np.abs(e - ref)*vol).sum()/(ref*vol).sum())
        out['thin_' + k] = float((np.abs(e - ref)*vol)[n//2:].sum()/(ref*vol)[n//2:].sum())
    print('E ref', ' '.join('%.3e' % x for x in ref[::4]))
    return out


def flux_edge(c, n=32, taus=(1000.0, 30.0), arms=('1', '3', '9', 'half')):
    """a sharp edge of opacity (chi dr = tau against 0.03, tau = 1000 and 30) that the gas
    carries outward at v = 10 = c/300 (cold: v >> its sound speed; heat 10 times the
    light's in the thick gas), 0.9, 0.3 and 0.1 (_9) cells a step, 12.6 cells in all,
    against 0.028; half: 0.056, how far the reference itself has converged.  T, E: L1 over the shells; Tmax, Emax: the largest of the shells
    within 4 of the edge; imp: L1 of the velocity the light gave the gas.  rho: the
    hydro's own dependence on the step (no fault of the light).  At 0.9 cells the peaks
    Tmax, Emax are the density's own error: the gas scheme carries 15 times the mass of
    the small steps into the peak's cell, and gas with that much mass outside it is that
    hot (the reference read at equal mass outside, not at equal r, gives a higher E there
    than the run).  At the same step with the gas at rest E is within .002."""
    f = 3.0 + 2.0*np.arange(n + 1)/n
    vol, dr, v = f[1:]**3 - f[:-1]**3, 2.0/n, 10.0
    sp, out = [], {}
    for tau in taus:
        for tag, steps in (('1', 14), ('3', 42), ('9', 126), ('half', 224), ('ref', 448)):
            if tag != 'ref' and tag not in arms:
                continue
            o = bath_keys('w60', n, 3.0, 5.0)
            o.update(TIGHT)
            o.update({'time/nlim': steps, 'time/dt_fixed': 12.6*dr/v/steps,
                      'time/cfl_number': 1.0e6, 'rad_vet/c_light': 3000.0,
                      'rad_vet/implicit_cfl': -1.0,
                      'rad_vet/arad': 1.0e12, 'problem/gas_rho': 6700.0,
                      'rad_vet/kappa_p': tau/dr/6700.0, 'rad_vet/kappa_s': 0.0,
                      'rad_vet/gas_feedback': 'true', 'problem/edge_f': 0.03/tau,
                      'problem/edge_r': 3.5, 'problem/gas_vr0': v, 'hydro/rsolver': 'hllc',
                      'rad_vet/implicit_ebath_x1max': 0.0, 'output1/dcycle': steps,
                      'output4/file_type': 'bin', 'output4/variable': 'hydro_w',
                      'output4/bin_double': 'true', 'output4/dcycle': steps,
                      'output4/dt': 0.0})
            sp.append(('bath_uniform.athinput', 't%g_%s' % (tau, tag), o, {}))
    ds = c.runs(sp)
    res = {}
    for d, (_, tag, _, _) in zip(ds, sp):
        r, u, p = shells(d, 'hydro_w', 'dens', 'velx', 'eint')
        res[tag] = (r, p*(2.0/3.0)/r, shells(d, 'vet', 'vet_e')[0], u - v)
    for tau in ('t%g' % x for x in taus):
        ref = res[tau + '_ref']
        i = int(np.argmin(np.diff(np.log(ref[0])))) + 1
        near = slice(i - 4, i + 4)
        for k in arms:
            x = res['%s_%s' % (tau, k)]
            l1 = [float((np.abs(a - b)*vol).sum()/(np.abs(b)*vol).sum())
                  for a, b in zip(x, ref)]
            for q, z in zip(('rho', 'T', 'E', 'imp'), l1):
                out['%s_%s_%s' % (tau, k, q)] = z
            for q, a in (('Tmax', 1), ('Emax', 2)):
                out['%s_%s_%s' % (tau, k, q)] = float(np.abs(x[a]/ref[a] - 1)[near].max())
        for a, q in enumerate(('rho', 'T', 'E', 'dv')):
            for k in arms + ('ref',):
                print(tau, q, '%-4s' % k, ' '.join('%9.2e' % y for y in
                                                   res['%s_%s' % (tau, k)][a][i-5:i+5]))
    return out


def flux_edge_short(c):
    """flux_edge at chi dr = 1000 with 0.3 and 0.1 cells a step, and the same gas (opacity
    per length, edge, distance travelled) at 0.3 cells a step on 32, 64 and 128 cells
    against 256, all read as volume means on 32 cells: ser_E, ser_T, ser_imp, L1 over the
    shells, order_E.  32 cells do not resolve the edge (1000 to .03 between two cells), at
    any step, so the largest error of E in the cells beside it (t1000_3_Emax) is a known limit.
    own_T, own_E, own_push: 32, 64, 128, 256 cells against a 1-D solver that shares nothing
    with this code (ref/flux_edge.txt), over the gas that began beyond the inner wall (r > 3.8125
    at the end): L1 of T and E, and the whole momentum the gas gained, over that solver's, minus 1.
    own_push is the hot gas's own pressure at its free edge, the light's is 1.5 % of it: the
    force of the light is not judged here.  ser_imp, the L1 of the velocity, is ruled by the
    nearly empty cells beyond the edge (3e-5 of the density: a little thick gas smeared into
    one of them changes its velocity by its own size): a known limit."""
    out = flux_edge(c, taus=(1000.0,), arms=('3', '9'))
    v, rungs, sp = 10.0, (32, 64, 128, 256), []
    for n in rungs:
        steps = 42*n//32
        o = bath_keys('w60', n, 3.0, 5.0)
        for k in ('mesh/nx2', 'mesh/nx3', 'meshblock/nx2', 'meshblock/nx3'):
            o[k] = 16
        o.update(TIGHT)
        o.update({'time/nlim': steps, 'time/dt_fixed': 12.6/16.0/v/steps,
                  'time/cfl_number': 1.0e6, 'rad_vet/c_light': 3000.0,
                  'rad_vet/implicit_cfl': -1.0, 'rad_vet/arad': 1.0e12,
                  'problem/gas_rho': 6700.0, 'rad_vet/kappa_p': 1000.0*16.0/6700.0,
                  'rad_vet/kappa_s': 0.0, 'rad_vet/gas_feedback': 'true',
                  'problem/edge_f': 0.03/1000.0, 'problem/edge_r': 3.5,
                  'problem/gas_vr0': v, 'hydro/rsolver': 'hllc',
                  'rad_vet/implicit_ebath_x1max': 0.0, 'output1/dcycle': steps,
                  'output4/file_type': 'bin', 'output4/variable': 'hydro_w',
                  'output4/bin_double': 'true', 'output4/dcycle': steps,
                  'output4/dt': 0.0})
        sp.append(('bath_uniform.athinput', 'ser%d' % n, o, {}))
    res = []
    for n, d in zip(rungs, c.runs(sp)):
        f = 3.0 + 2.0*np.arange(n + 1)/n
        vol = np.diff(f**3).reshape(32, -1)
        r, u, p = shells(d, 'hydro_w', 'dens', 'velx', 'eint')
        r, p, e, m = [(x.reshape(32, -1)*vol).sum(1)/vol.sum(1) for x in
                      (r, p, shells(d, 'vet', 'vet_e')[0], r*(u - v))]
        res.append((p*(2.0/3.0)/r, e, m/r, m))
    w = vol.sum(1)
    z = np.loadtxt(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ref',
                                'flux_edge.txt')).T
    for q, y, name in ((0, z[1], 'T'), (1, z[2], 'E')):
        out['own_' + name] = [float((np.abs(a[q][13:] - y)*w[13:]).sum()/(y*w[13:]).sum())
                              for a in res]
    out['own_push'] = [float((a[3][13:]*w[13:]).sum()/(z[3]*w[13:]).sum() - 1.0)
                       for a in res]
    for q, name in enumerate(('T', 'E', 'imp')):
        z = res[-1][q]
        out['ser_' + name] = [float((np.abs(a[q] - z)*w).sum()/(np.abs(z)*w).sum())
                              for a in res[:-1]]
    out['order_E'] = [float(np.log2(a/b)) for a, b in zip(out['ser_E'], out['ser_E'][1:])]
    return out


GRAZE_RUNS = (('', 1.0e4, 0.5), ('_half', 1.0/0.0375, 0.7))
GRAZE_CACHE = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ref',
                           'graze_ref_%s.npz')


def graze_exact(g0, tag, gr, chi, src, q, dark, own, k, ndir, seed):
    """graze's exact cell means (graze_ref over the sampled cells q, cell_light over the
    clump's own cells): minutes of numpy that depend only on the grid and the start's chi
    and source (kinematic gas without feedback), not on the code under test.  Read from
    ref/graze_ref_<g>.npz (make_graze_ref.py: these same functions on a run's start) when
    it holds this start (chi, source to 1e-12, the same q, dark, own, k, ndir, seed), else
    computed here (the same numbers, slowly)."""
    f = GRAZE_CACHE % g0
    if os.path.exists(f):
        z = np.load(f)
        if ('ref' + tag in z and 'skin' in z and all(int(z[a]) == b for a, b in (
                ('k', k), ('ndir', ndir), ('seed', seed))) and
                all(z[a + tag].shape == b.shape and np.array_equal(z[a + tag], b)
                    for a, b in (('q', q), ('dark', dark), ('own', own))) and
                all(z[a + tag].shape == b.shape and np.allclose(z[a + tag], b, rtol=1e-12,
                                                                atol=0.0)
                    for a, b in (('chi', chi), ('src', src)))):
            return z['ref' + tag], z['ro' + tag]
        print('geo_graze_%s%s: %s does not hold this start, the exact light computed '
              '(make_graze_ref.py)' % (g0, tag, os.path.basename(f)), flush=True)
    return (graze_ref(gr, chi, src, q, dark, k, ndir, seed),
            cell_light(gr, chi, src, own, PATH, seed=seed))


def advect_contact(c, kap=1.0e6, n=128):
    """two moving contacts (rad_advect_pulse with a top hat, 12 cells wide, opaque: no light
    diffuses): E up 16 times, gas pressure down, gas + light pressure uniform, dx = 4, for 4.5
    cells at v.  v: the largest |v - v0| over the sound speed of gas + light, P: of the total
    pressure from uniform, pos and width: the light's centre (cells) and its share outside
    the exact hat, over its excess.  rest: the same at v = 0 (exact: 0)"""
    out = {}
    for tag, v0 in (('', 3.0e7), ('rest_', 0.0)):
        d = c.run('rad_advect_pulse.athinput', 'v%g' % v0, {
            'problem/pulse_hat': 'true', 'problem/pulse_v': v0, 'rad_vet/kappa_p': kap,
            'mesh/nx1': n, 'meshblock/nx1': n, 'mesh/x2min': -1024.0/n, 'mesh/x2max': 1024.0/n,
            'time/tlim': 0.6e-6})
        x = vett.cell_centres(d)[0]
        w = vett.read_bin(vett.bins(d, 'hydro_w')[-1])
        y = vett.read_bin(vett.bins(d, 'vet')[-1])
        f = lambda z: z.mean((0, 1))
        r, u, pg, e = f(w['dens']), f(w['velx']), f(w['eint'])*2.0/3.0, f(y['vet_e'])
        p = pg + e/3.0
        p0, cs = np.median(p), np.sqrt(4.0/3.0*np.median(p)/r.min())
        s = (x - v0*w['time'] + 256.0) % 512.0 - 256.0     # (in the gas's frame)
        q = e - e.min()
        ex = (np.abs(s) < 24.0)*q.max()
        out.update({tag + 'v': float(np.abs(u - v0).max()/cs),
                    tag + 'P': float(np.abs(p/p0 - 1).max()),
                    tag + 'pos': float(abs((s*q).sum()/q.sum())*n/512.0),
                    tag + 'L1': float(np.abs(q - ex).sum()/ex.sum()),
                    tag + 'E_over': float(e.max()/(4.8032223745536764e-45*(
                        7.0853217799446490e14)**4) - 1)})
    return out


def graze(c, g, n=16, steps=32, k=0, ndir=400, seed=0, runs=None):
    """light that crosses a clump at a grazing angle: shadow's two spheres on a line that
    goes 4 cells along x2 and 4 along x3 for each along x1, the second one opaque or of
    one optical depth a cell (_half), in steady light.  The exact light is its CELL MEAN
    (graze_ref, trace_mean: the code's E is a cell mean; in the shade the mean is up to
    12 % above the centre's value, which an exact cell-mean solver would be charged
    with).  Over the cells behind the clump that it darkens most (exact centre E below
    0.5, _half: 0.7 of that without it; the centre trace picks the cells only): shade: E
    over the exact E; EJ: E over the J of the rays; clump, clumpE: J, E minus the exact
    light in the clump's own cells (at most 256 of them; cell_light: with the light they
    absorb in their skin, about .0015 here for the opaque clump), over the exact mean of the
    thin cells (light booked through an opaque cell shows here, a skin without its too); L1,
    L1_J: the mean
    |difference| of E, of J from the exact light over the thin cells within 0.25 of the
    clump.  sp: the full sphere (spf), its exact light from the finer graze_fine_sp.npz (more
    points a cell, 5 x the directions, half the steps; old_: against graze_ref_sp, itself 3.6 %
    off that);
    spw: fine_, beside it, no limit."""
    out, g0, g = {}, g, {'sp': 'spf', 'spw': 'sp'}.get(g, g)
    e1 = np.array([1.0, 4.0, 4.0]) @ frame(g, CENTRE)/33**0.5
    o = dict(VSC, **RAYJ)
    for tag, chi2, low in (runs or GRAZE_RUNS):
        sph = [(CENTRE - 0.18*e1, 0.07, 1.0e4, 1.0), (CENTRE, 0.08, chi2, 1.0e-3)]
        gr, e, chi, s, d = objects(c, g, 'clump' + tag, o, n, sph, steps)
        jr = rays_j(d).ravel()
        q, w = sample(gr, chi, CENTRE, 0.0, 0.25, 400)
        x = gr.x.reshape(-1, 3)[q]
        bare = trace_kept(gr, np.where(s > 0.5, chi, 1e-10), s, x, PATH)
        dark = (trace_kept(gr, chi, s, x, PATH) < low*bare) & (
            ((x - CENTRE)*e1).sum(1) > 0)
        e = e.ravel()
        own = np.nonzero((chi.ravel() > 1e-3) & (s.ravel() < 0.5))[0]
        if len(own) > 256:          # (spt: 1028 of them; a fixed draw of 256)
            own = np.sort(np.random.default_rng(5).choice(own, 256, replace=False))
        ref, ro = graze_exact(g0, tag, gr, chi, s, q, dark, own, k, ndir, seed)
        f, other = GRAZE_CACHE.replace('_ref_', '_fine_') % g0, None
        if os.path.exists(f):
            z = np.load(f)
            if 'ref' + tag in z and np.array_equal(z['q' + tag], q):
                other = z['ref' + tag]
        if g0 == 'sp' and not runs:
            if other is None:
                raise RuntimeError('geo_graze_sp: %s does not hold these cells' % f)
            ref, other = other, ref
        ew, jw, rw = e[q]*w, jr[q]*w, ref*w
        if other is not None:
            n2, z = 'old_' if g0 == 'sp' else 'fine_', other*w
            out[n2 + 'shade' + tag] = float(ew[dark].sum()/z[dark].sum())
            out[n2 + 'L1' + tag] = float(np.abs(ew - z).sum()/z.sum())
            out[n2 + 'ref' + tag] = float(np.abs(rw - z).sum()/z.sum())
        out['shade' + tag] = float(ew[dark].sum()/rw[dark].sum())
        out['EJ' + tag] = float(ew[dark].sum()/jw[dark].sum())
        out['clump' + tag] = float((jr[own] - ro).mean()/ref.mean())
        out['clumpE' + tag] = float((e[own] - ro).mean()/ref.mean())
        out['L1' + tag] = float(np.abs(ew - rw).sum()/rw.sum())
        out['L1_J' + tag] = float(np.abs(jw - rw).sum()/rw.sum())
        out['cells' + tag] = int(dark.sum())
    return out


def wall(c, g):
    """two small spheres (T = 1 and 1e-3) in near-vacuum on a grid with an open inner
    wall, 6 light crossings: light that enters a cell at the edge of the hollow core's
    shadow must leave it.  E_max: the largest E anywhere (no source is above 1); L1,
    ratio: E against the exact light in thin cells of the three rows nearest the wall
    (cart: nearest any wall, all are open), 600 of them; over: the largest E / exact of
    these and of the 200 brightest, where the exact light is above 1e-3; pile: the same
    over the largest of the exact light, the rays' own J and 1e-3 (a cell that is dark
    in both but holds E counts, with a finite number): E the rays do not hold."""
    # (cart: light piled up at 32 cells and 64 steps, not at 16 and 32)
    e1, n, steps = axes('radial'), *((32, 64) if g == 'cart' else (16, 32))
    gr, e, chi, s, d = objects(c, g, 'two', dict(VSC, **RAYJ), n, [
        (CENTRE - 0.18*e1, 0.07, 20.0, 1.0), (CENTRE, 0.08, 20.0, 1.0e-3)], steps,
        4.0/CL)
    row = np.zeros(e.shape, dtype=bool)
    row[..., :3] = True
    if g == 'cart':
        row[..., -3:] = row[..., :3, :] = row[..., -3:, :] = True
        row[:3] = row[-3:] = True
    p = np.nonzero((row & (chi < 1e-3)).ravel())[0]
    q = np.sort(np.random.default_rng(5).choice(p, min(len(p), 600), replace=False))
    b = p[np.argsort(e.ravel()[p])[-200:]]
    w = np.broadcast_to(gr.vol, e.shape).ravel()[q]
    f = trace_kept(gr, chi, s, gr.x.reshape(-1, 3)[np.append(q, b)], PATH)
    j = rays_j(d)
    j = 0.0 if j is None else j.ravel()[np.append(q, b)]
    ref, y, z = f[:len(q)], e.ravel()[q], e.ravel()[np.append(q, b)]
    # (the rays' own J in the same cells, curved meshes: E against J)
    jr, xj = rays_jr(d), {}
    if jr is not None:
        yj = jr.ravel()[q]
        xj = {'J_max': float(jr.max()), 'ratioJ': float((yj*w).sum()/(ref*w).sum()),
              'L1J': float((np.abs(yj - ref)*w).sum()/(ref*w).sum()),
              'E_over_J': float((y*w).sum()/max((yj*w).sum(), 1e-300))}
    return {**xj, 'E_max': float(e.max()), 'ratio': float((y*w).sum()/(ref*w).sum()),
            'L1': float((np.abs(y - ref)*w).sum()/(ref*w).sum()),
            'over': float((z/f)[f > 1e-3].max()),
            'pile': float((z/np.maximum(np.maximum(f, j), 1e-3)).max())}


# the cells across of bits and ranks: blocks of half of them must hold the rays' lateral
# band (sp: with the wall at 0.2, not 0.1), else sp stops and cart differs by 1 % (blocks
# of 8 cells, band 17); spf: phi is cut into blocks of n, cs: into its panels
BITS_N = {'cart': 32, 'sp': 32, 'spf': 16, 'cs': 16}


# cells across, MeshBlock: blocks smaller than the rays' band
BITS_B = {'cart': (16, 8), 'sp': (32, 8), 'cs': (16, 8)}


def bits_run(c, g, tag, over, n=0, **kw):
    """8 steps of wall's two spheres in tile mode, tiles of half the cells"""
    e1, n = axes('radial'), n or BITS_N[g]
    o, t = geo_keys(g, n), n//2 if g in ('cart', 'sp') else n
    o.update({'problem/cyl_n': 2, 'time/nlim': 8, 'time/tlim': 1.0,
                            'time/dt_fixed': 6.25e-5, 'mesh/layout_invariant_mode':
                            'tile', 'mesh/layout_tile': t, 'mesh/layout_tile_x1': n//2})
    if g == 'sp':
        o['mesh/x1min'] = 0.2
    for q, s in enumerate([(CENTRE - 0.18*e1, 0.07, 20.0, 1.0),
                           (CENTRE, 0.08, 20.0, 1.0e-3)]):
        o.update(sphere_keys(q, *s))
    return c.run('geo_objects.athinput', tag, dict(o, **over), **kw)


def together(c, keys, joint, single):
    """many settings that must each leave the plain run's bits (keys): with a pool all of
    them on in one run first.  joint() gives [(run, plain run, last dumps only)]; where they
    agree to the last bit (and hold no NaN) every key is 0.  Else single(c), each setting in
    a run of its own (in alone/), whose keys name the one at fault; a difference that none of
    them shows is an error too.  At work beside the test: {key: Later}"""
    if 'VETT_POOL' not in os.environ:
        return single(c)

    def work():
        try:
            d = max(vett.compare_now(b, a, last_only=q)[1] for a, b, q in joint())
            why = 'differs by %.3g' % d
        except RuntimeError as e:   # (a run that stopped)
            d, why = np.inf, str(e)
        if d == 0.0:
            return dict.fromkeys(keys, 0.0)
        print('%s %s: all settings at once: %s; now each alone' % (
            c.name, ' '.join(keys), why), flush=True)
        q = copy.copy(c)
        q.top, q.pend = os.path.join(c.top, 'alone'), []
        out = pool.settle(single(q))
        if all(out[k] == 0.0 for k in keys):
            raise RuntimeError('all settings at once: %s; each alone: no difference' % why)
        return out
    x = pool.later(work)
    return {k: x[k] for k in keys}


def all_on(c, g):
    """bits' run on the fewest MeshBlocks (one), and on 4 ranks, every MeshBlock cut along
    x1, x2 and x3 (cs x1 only, spf not x2), its invalid slots NaN (dbg_poison), with a
    restart file at half the steps (all); both with one set of sums (SAME_ON_RANKS)"""
    n, same = BITS_N[g], {'rad_vet/ray_lc_leaves': 4}
    o = {'meshblock/nx' + k: n if g == 'spf' and k == '3' else n//2
         for k in {'cs': '1', 'spf': '13'}.get(g, '123')}
    return bits_run(c, g, 'one', same), bits_run(c, g, 'all', dict(o, **same, **{
        'rad_vet/dbg_poison': 'nan', 'output9/file_type': 'rst', 'output9/dcycle': 4,
        'output9/compress': 'false'}), ranks=4)


def small_blocks(c, g, *poison):
    """(run, plain run, False) of MeshBlocks of BITS_B's few cells (spf: bits' own), half as
    many along x1 too, poisoned, against one; on one rank, with the test's own sums"""
    n, m = BITS_B.get(g, (BITS_N[g], BITS_N[g]))
    t = {'mesh/layout_tile': m}
    a = bits_run(c, g, 's1', t, n=n)
    return [(bits_run(c, g, 's2_' + p, dict(t, **{
        'meshblock/nx1': n//2, 'meshblock/nx2': m, 'meshblock/nx3': m,
        'rad_vet/dbg_poison': p}), n=n), a, False) for p in poison]


def go_on(c, d, tag, at=1, ranks=1, n=8, **over):
    """the run of n steps that goes on from file number at of run d"""
    return c.run('', tag, dict({'time/nlim': n, 'output9/dcycle': 1000}, **over),
                 ranks=ranks, restart=os.path.abspath(vett.glob_rst(d)[at]))


BIG = {'rad_vet/dbg_poison': 'big'}


def bits(c, g):
    """wall's two spheres, 8 steps on one rank: the fewest MeshBlocks (1; spf 2, cs 6)
    against blocks of half the cells along x1, x2 and x3 (cs x1 only, spf not x2), and 4 +
    4 steps with a restart from a plain and from a packed file (restart_packed): the
    largest difference of the dumps; finite: no NaN.  With a pool all of it in one run first
    (together, all_on), which goes on from its file at step 4 on one rank, and from the packed
    file that this one writes at step 6."""
    def joint():
        one, al = all_on(c, g)
        b = small_blocks(c, g, 'nan')
        r = go_on(c, al, 'all_rst', **{'output9/dcycle': 2, 'output9/compress': 'true'})
        return [(al, one, False), (r, one, True), (go_on(c, r, 'all_packed', 0), one, True)] + b

    keys = ['blocks_x' + k for k in {'cs': '1', 'spf': '13'}.get(g, '123')] + [
        'band_past_block']*(g in BITS_B) + ['restart', 'restart_packed']
    return dict({'finite': True}, **together(c, keys, joint, lambda q: bits_alone(q, g)))


def bits_alone(c, g):
    """geo_bits, each setting in a run of its own"""
    n, a = BITS_N[g], bits_run(c, g, 'one', {})
    # (every run starts before the first is read, a restart when its file is there)
    pairs = [('blocks_x' + k, a, bits_run(c, g, 'x' + k, {
        'meshblock/nx' + k: n if g == 'spf' and k == '3' else n//2}))
        for k in {'cs': '1', 'spf': '13'}.get(g, '123')]
    if g in BITS_B:
        # MeshBlocks smaller than the rays' band (cart 17 cells, sp 30): it reaches over
        # the neighbour block, on cart past the vacuum wall behind it
        n, m = BITS_B[g]
        t = {'mesh/layout_tile': m}
        pairs.append(('band_past_block', bits_run(c, g, 's1', t, n=n), bits_run(
            c, g, 's2', dict(t, **{'meshblock/nx2': m, 'meshblock/nx3': m}), n=n)))
    # (plain, then packed: <output>/compress, the production restart files)
    half = [(tag, bits_run(c, g, 'half' + tag, {
        'time/nlim': 4, 'output9/file_type': 'rst', 'output9/dcycle': 4,
        'output9/compress': pk})) for tag, pk in (('', 'false'), ('_packed', 'true'))]
    for tag, d in half:
        b = c.run('', 'restart' + tag, {'time/nlim': 8, 'output9/dcycle': 1000},
                  restart=os.path.abspath(vett.glob_rst(d)[-1]))
        pairs.append(('restart' + tag, a, b))
    out = {'finite': bool(np.all(np.isfinite(vett.last_bin(a, 'vet')['vet_e'])))}
    for k, x, y in pairs:
        out[k] = vett.compare_dirs(x, y, last_only=True)[1]
    return out


def lc_edge(c, g='sp'):
    """ray_lc's held light has more than 2^32 numbers a rank on a production star, no test's
    run has: bits' run as it is and with dbg_lc_edge (the segments' numbers begin so high
    that the light's place 2^32 is among the rank's own; ~40 GB more on the GPU), with
    stored light and with static lines: the largest difference of the dumps, bitwise;
    finite: no NaN. (star_small with one light read in 32-bit places: F up to 1e-1 off.)"""
    c.keys = dict(c.keys, **{'rad_vet/ray_lc': 'true'})
    out = {'finite': True}
    for tag, o in (('stored', {'rad_vet/ray_lc_old': 3}),
                   ('static', {'rad_vet/ray_lc_old': 0})):
        a, b = [bits_run(c, g, tag + e, dict(o, **k)) for e, k in (
            ('', {}), ('_edge', {'rad_vet/dbg_lc_edge': 'true'}))]
        out['finite'] &= bool(np.all(np.isfinite(vett.last_bin(a, 'vet')['vet_e'])))
        out[tag] = vett.compare_dirs(a, b, last_only=True)[1]
    return out


def ranks(c, g):
    """bits' run on 1 rank against 4 (2 x 2 blocks; spf 4 along phi, cs its 6 panels); with a
    pool geo_bits' run with all settings on, on 4 ranks (together)"""
    def single(c):
        n = BITS_N[g]
        o = {'cs': {}, 'spf': {'meshblock/nx3': n}}.get(g, {
            'meshblock/nx2': n//2, 'meshblock/nx3': n//2})
        a, b = [bits_run(c, g, 'np%d' % q, o, ranks=q) for q in (1, 4)]
        return {'ranks': vett.compare_dirs(a, b, last_only=True)[1]}
    return together(c, ['ranks'], lambda: [(*all_on(c, g)[::-1], False)], single)


def cross_stall(c, g):
    """solves that stall and then take the cross flux of the off-diagonal stress into their
    rows (CrossOperator): one glowing opaque sphere in clear gas, the gas coupled, on the
    full sphere with its poles (spf) and beside a cubed-sphere seam (cs), 4 steps.  cross:
    such solves of the plain run; slope_off: those that stalled with it too; failed: solves
    given up; made: the most E a floor made in a step (all E: ~1); layout: the plain run's dumps (the fewest MeshBlocks, one rank)
    against 4 ranks, blocks cut along x1 (spf x3 too), their invalid slots NaN; restart:
    against the last 2 steps from that run's file"""
    n, sph = BITS_N[g], [(CENTRE - 0.18*axes('lateral'), 0.07, 1.0e4, 1.0)]
    o = dict(geo_keys(g, n), **{
        'problem/cyl_n': 1, 'time/nlim': 4, 'time/tlim': 1.0, 'time/dt_fixed': STEADY/16,
        'mesh/layout_invariant_mode': 'tile', 'mesh/layout_tile': n,
        'mesh/layout_tile_x1': n//2, 'rad_vet/gas_feedback': 'true', 'rad_vet/verbose': 2})
    o.update(sphere_keys(0, *sph[0]))
    a = c.run('geo_objects.athinput', 'one', o)
    b = c.run('geo_objects.athinput', 'all', dict(o, **{
        'meshblock/nx1': n//2, 'meshblock/nx3': n, 'rad_vet/dbg_poison': 'nan',
        'output9/file_type': 'rst', 'output9/dcycle': 2}), ranks=4)
    r = go_on(c, b, 'rst', n=4)
    text = open(os.path.join(a, 'run.log'), errors='replace').read()
    return {'cross': text.count('CLEAN CROSS'), 'slope_off': text.count('CLEAN GNSW'),
            'failed': len(re.findall(r'NON-CONVERGED|solve failed', text)),
            'made': max([0.0] + [float(v) for v in re.findall(
                r'implicit_pos_floor created (\S+) of E', text)]),
            'layout': vett.compare_dirs(a, b, last_only=True)[1],
            'restart': vett.compare_dirs(a, r, last_only=True)[1]}


LC_FILE = {'output9/file_type': 'rst', 'output9/dcycle': 2}


def lc_run(c, g, tag, over, ranks):
    """bits' run on half its cells across in 2 x 2 blocks (cs: a panel), 4 steps: what the
    ranks do with the lines is the same in every step, on a small grid as on a large one"""
    n = BITS_N[g]//2
    return bits_run(c, g, tag, dict({
        'meshblock/nx2': n//2, 'meshblock/nx3': n//2, 'mesh/layout_tile': n//2,
        'rad_vet/ray_lc': 'true', 'time/nlim': 4}, **over), n, ranks=ranks)


def lc_leaves(c, n=4):
    """lines tallied in n leaves (ray_lc_leaves; n ranks then hold one tally each and
    take the others' parts over the batch's light): 4 steps of bits' run (lc_run) on 1, 2
    and 4 ranks (r2, r4), and the 4 ranks' file of step 2, when both old lights are there,
    carried on by 1, 2 and 4: it holds the leaves, the key is not named again (rst1, rst2,
    rst4).  more: n/2 leaves named, n ranks: n are taken.  said: the log names n leaves in
    every run"""
    q = {'rad_vet/ray_lc_leaves': n}
    d = {r: lc_run(c, 'sp', 'np%d' % r, dict(q, **(LC_FILE if r == 4 else {})), r)
         for r in (1, 2, 4)}
    f, out = os.path.abspath(vett.glob_rst(d[4])[1]), {}   # (start, middle, end)
    for r in (2, 4):
        out['r%d' % r] = vett.compare_dirs(d[1], d[r], last_only=True)[1]
    for r in (1, 2, 4):
        d['s%d' % r] = c.run('', 'rst%d' % r, {'output9/dcycle': 1000}, restart=f, ranks=r)
        out['rst%d' % r] = vett.compare_dirs(d[1], d['s%d' % r], last_only=True)[1]
    d['more'] = lc_run(c, 'sp', 'more', {'rad_vet/ray_lc_leaves': n//2}, n)
    out['more'] = vett.compare_dirs(d[1], d['more'], last_only=True)[1]
    out['said'] = int(all(' %d leaves on ' % n in open(os.path.join(x, 'run.log')).read()
                          for x in d.values()))
    return out


def lc_own(c, g='sp'):
    """lines with ray_lc_leaves = 0, a leaf a rank: 4 steps of bits' run (lc_run).
    Bitwise: 4 ranks twice (again), 4 ranks against 4 leaves named (tree), a restart on 4
    ranks from their file of step 2 (rst4).  Round-off, the largest relative difference: 1,
    2, 3 ranks (cs also 6, 12) against 4 (r1, r2, ..); 1 and 3 ranks that go on from the 4
    ranks' file (rst1, rst3) and 1 from a file of 4 leaves (old1); the file's light is
    found by its lines (read)"""
    rk = (1, 2, 3) + ((6, 12) if g == 'cs' else ())
    q, n4 = {'rad_vet/ray_lc_leaves': 0}, {'rad_vet/ray_lc_leaves': 4}
    # (the fresh runs at once, then the four restarts)
    arms = [('own%d' % r, dict(q, **(LC_FILE if r == 4 else {})), r) for r in rk + (4,)]
    arms += [('again', q, 4), ('tree', dict(n4, **LC_FILE), 4)]
    ds = c.par(*[functools.partial(lc_run, g=g, tag=t, over=o, ranks=r)
                 for t, o, r in arms])
    d = dict(zip(rk + (4,), ds))
    diff = lambda b, k: vett.compare_dirs(d[4], b, last_only=True)[k]  # noqa: E731
    two = dict(again=ds[-2], tree=ds[-1])
    on, said, h = {'output9/dcycle': 1000}, [], (d[4], two['tree'])
    out = {k: diff(x, 1) for k, x in two.items()}
    go = (('rst4', 0, 4, {}), ('rst1', 0, 1, {}), ('rst3', 0, 3, {}),
          ('old1', 1, 1, {'rad_vet/ray_lc_leaves': 0}))
    for (k, i, r, p), x in zip(go, c.runs([
            ('', k, dict(on, **p), {'ranks': r, 'restart': os.path.abspath(
                vett.glob_rst(h[i])[1])}) for k, i, r, p in go], c.jobs)):   # (start, middle, end)
        out[k] = diff(x, 1 if r == 4 else 2)
        said.append('read line by line' in open(os.path.join(x, 'run.log')).read())
    for r in rk:
        out['r%d' % r] = diff(d[r], 2)
    out['read'] = int(said == [False, True, True, True])
    return out


def lc_ranks(c, g):
    """lines on 6 and 12 ranks, no power of two (each has several branches of the leaves'
    tree, 16 leaves), against 1: two steps of bits' run, 16 cells across in blocks of 4"""
    o = {'meshblock/nx2': 4, 'meshblock/nx3': 4, 'mesh/layout_tile': 4, 'time/nlim': 2,
         'rad_vet/ray_lc': 'true', 'rad_vet/ray_lc_old': 0, 'rad_vet/ray_lc_ang': 0.3,
         'rad_vet/ray_lc_leaves': 16}
    d = {r: bits_run(c, g, 'np%d' % r, o, 16, ranks=r) for r in (1, 6, 12)}
    out = {'r%d' % r: vett.compare_dirs(d[1], d[r], last_only=True)[1] for r in (6, 12)}
    out['said'] = int(all(' 16 leaves on ' in open(os.path.join(x, 'run.log')).read()
                          for x in d.values()))
    out['finite'] = bool(np.all(np.isfinite(vett.last_bin(d[1], 'vet')['vet_e'])))
    return out


def x1(c, g='sp'):
    """bits' run with several MeshBlocks along x1 (layout_tile_x1 8 in every run; the
    sweep level by level, a level's first shell from its x1 ghost shell, ScX1Hand): one
    MeshBlock against 2 and 4 along x1 on one rank (x1_2, x1_4), 4 along x1 on 4 ranks
    (ranks_x1), 2 along x1 x 2 along x2 on 4 ranks (ranks_x1x2) and 4 along x1 restarted
    after 4 of 8 steps (restart_x1); the largest difference of the last dumps; finite: no
    NaN.  With a pool first 4 along x1 x 2 along x2 on 4 ranks, and one rank that goes on
    from its file (together)."""
    n, t = BITS_N[g], {'mesh/layout_tile_x1': 8}

    def joint():
        a = bits_run(c, g, 'one', t)
        b = bits_run(c, g, 'all', dict(t, **{
            'meshblock/nx1': n//4, 'meshblock/nx2': n//2, 'output9/file_type': 'rst',
            'output9/dcycle': 4}), ranks=4)
        return [(b, a, False), (go_on(c, b, 'all_rst'), a, True)]
    return dict({'finite': True}, **together(
        c, ['x1_2', 'x1_4', 'ranks_x1', 'ranks_x1x2', 'restart_x1'], joint,
        lambda q: x1_alone(q, g, n, t)))


def x1_alone(c, g, n, t):
    """geo_x1, each setting in a run of its own"""
    a = bits_run(c, g, 'one', t)
    out = {'finite': bool(np.all(np.isfinite(vett.last_bin(a, 'vet')['vet_e'])))}
    for tag, o, r in (('x1_2', {'meshblock/nx1': n//2}, 1),
                      ('x1_4', {'meshblock/nx1': n//4}, 1),
                      ('ranks_x1', {'meshblock/nx1': n//4}, 4),
                      ('ranks_x1x2', {'meshblock/nx1': n//2, 'meshblock/nx2': n//2}, 4)):
        out[tag] = vett.compare_dirs(a, bits_run(c, g, tag, dict(t, **o), ranks=r),
                                     last_only=True)[1]
    # 4 along x1: 4 + 4 steps with a restart against one MeshBlock's 8 (restart_x1)
    d = bits_run(c, g, 'x1_4half', dict(t, **{'meshblock/nx1': n//4, 'time/nlim': 4,
                                             'output9/file_type': 'rst',
                                             'output9/dcycle': 4}))
    r = c.run('', 'x1_4rst', {'time/nlim': 8, 'output9/dcycle': 1000},
              restart=os.path.abspath(vett.glob_rst(d)[-1]))
    out['restart_x1'] = vett.compare_dirs(a, r, last_only=True)[1]
    return out


def lay_rows(g):
    """bits' run on 2:1 lateral layers with two rows per layer: the interface half way along x1
    (sp 0.45 of 0.2 .. 0.7, cs 0.4 of 0.15 .. 0.65; the slab its centre)"""
    n = BITS_N[g]
    return {'mesh/layout_tile_x1': n//4, 'mesh/layer_f': '2:1', 'mesh/layer_x1':
            {'cart': float(CENTRE[0]), 'sp': 0.45, 'cs': 0.4}[g], 'mesh/layer_rows': '2:2',
            'meshblock/nx1': n//4, 'meshblock/nx2': n//2, 'meshblock/nx3': n//2,
            'mesh/layout_tile': n//2}


def rows_on(c, g):
    """lay_rows' run, and on 4 ranks with NaN in the invalid slots and a restart file at step 4"""
    t = lay_rows(g)
    return bits_run(c, g, 'lay2', t), bits_run(c, g, 'lay2_all', dict(t, **{
        'rad_vet/dbg_poison': 'nan', 'output9/file_type': 'rst', 'output9/dcycle': 4}), ranks=4)


def layer(c, g='sp'):
    """bits' run on 2:1 lateral layers (layer_f 2:1, the coarse layer inside, the
    interface in the middle of x1, layer_rows 1:1; 2 x 2 MeshBlocks across the fine layer, one
    across the coarse; a level's x1 ghost shell across the interface through
    ScX1Layer): blocks_lat, the same grid with MeshBlocks of half the lateral cells (the
    largest difference relative to the variable's largest |value|: the layered gas's
    own round-off, ~1e-10, not bitwise without rays either); rows_2, two rows per layer
    (relative; the rows' x1 grid differs at round-off); ranks, the two rows per layer on
    1 against 4 ranks (bitwise); restart, the two rows 4 + 4 steps with a restart against
    their 8 (bitwise); finite: no NaN; E_ratio: the mean of vet_e against the
    same run without layers."""
    n, t = BITS_N[g], dict(lay_rows(g), **{'mesh/layer_rows': '1:1',
                                           'meshblock/nx1': BITS_N[g]//2})
    # (every run that needs no other one starts first)
    a = bits_run(c, g, 'lay1', dict(t, **{'rad_vet/dbg_lay_book': 'true'}))
    lat = bits_run(c, g, 'lat', dict(t, **{'meshblock/nx2': n//4, 'meshblock/nx3': n//4,
                                           'mesh/layout_tile': n//4}))
    b, al = rows_on(c, g)
    f = bits_run(c, g, 'flat', {k: v for k, v in t.items() if 'layer' not in k})
    nf, cv = 2*n if g == 'cs' else n, {n: (a, f)}   # (cv: layered and flat by cells)
    for nn, tg in ((nf//2, 'cvh'), (nf, 'cvf')):
        if nn != n:
            tt = dict(t, **{'mesh/layout_tile_x1': nn//4, 'meshblock/nx1': nn//2,
                            'meshblock/nx2': nn//2, 'meshblock/nx3': nn//2,
                            'mesh/layout_tile': nn//2})
            cv[nn] = (bits_run(c, g, tg + '_lay', tt, n=nn),
                      bits_run(c, g, tg + '_flat', {k: v for k, v in tt.items()
                                                    if 'layer' not in k}, n=nn))

    def single(c):
        t2 = dict(lay_rows(g), **{'output9/file_type': 'rst', 'output9/dcycle': 4})
        w, np4 = bits_run(c, g, 'lay2', t2), bits_run(c, g, 'lay2_np4', lay_rows(g), ranks=4)
        return {'ranks': vett.compare_dirs(w, np4, last_only=True)[1],
                'restart': vett.compare_dirs(w, go_on(c, w, 'lay2_rst'), last_only=True)[1]}
    e = vett.last_bin(a, 'vet')['vet_e']
    out = {'finite': bool(np.all(np.isfinite(e))),
           'blocks_lat': vett.compare_dirs(a, lat, last_only=True)[2],
           'rows_2': vett.compare_dirs(a, b, last_only=True)[2]}
    out.update(together(c, ['ranks', 'restart'], lambda: [
        (al, b, False), (go_on(c, al, 'all_rst'), b, True)], single))
    out['E_ratio'] = float(np.mean(e)/np.mean(vett.last_bin(f, 'vet')['vet_e']))
    out.update(lay_book(a, False))
    # convergence of the layered answer to the uniform one: L1 = sum w |E_lay - E_flat| /
    # sum w E_flat (w the cell volumes' lateral weight; the coarse layer read on the fine
    # grid) at n/2 and n; conv = L1(n)/L1(n/2) (< 1: the layered mesh converges to the
    # uniform answer); cs at n and 2 n: at n/2 the coarse layer has 4 cells a panel side,
    # its ghosts reach the chart's edge (Mesh::CsPanelCheck: more than 2 nghost = 6)
    def far(lay, flat, nn):
        la, fl = (vett.last_bin(q, 'vet')['vet_e'] for q in (lay, flat))
        th = np.linspace(np.pi/3, 2*np.pi/3, nn + 1) if g == 'sp' else None
        w = (np.cos(th[:-1]) - np.cos(th[1:]))[None, :, None] if th is not None and \
            fl.shape[1] == nn else np.ones((1, fl.shape[1], 1))
        return float((w*np.abs(la - fl)).sum()/(w*fl).sum())
    out['L1_half'], out['L1'] = far(*cv[nf//2], nf//2), far(*cv[nf], nf)
    out['conv'] = out['L1']/out['L1_half'] if out['L1_half'] > 0.0 else 0.0
    return out


def arms_at_once():
    """concurrent runs of a multi-arm test: one per 8 CPUs (a 4-rank arm runs 4 ranks x
    the threads; 4 arms on a 6-CPU gate slot oversubscribed it 17x), 1 to 4"""
    if 'VETT_POOL' in os.environ:   # (the pool gives each its place)
        return 64
    try:   # (the CPUs this job may use, not the node's)
        nc = len(os.sched_getaffinity(0))
    except AttributeError:
        nc = os.cpu_count() or 8
    return max(1, min(4, nc//8))


POISON = ('nan', 'big')
# no light through the inner end (an open one takes the lines down to it: run_tests.py)
SHUT = {'rad_vet/implicit_bc_x1min': 'flux', 'rad_vet/implicit_flux_x1min': 0.0,
        'rad_vet/implicit_ebath_x1min': None}


def poison(c, g):
    """the poison gate (dbg_poison, docs/vet_clean/SCHEME.md "Valid ranges"): bits' run
    with every slot outside an array's valid range poisoned after each fill (the ghosts
    an exchange must fill or that lie past its declared depth, the rays' band slots
    before each sweep, the out-of-slab slot) by NaN and by 1e300 (what an fmax floor
    would swallow of a NaN), against the same run unpoisoned: bitwise, else some kernel
    reads outside a valid range.  Layouts that put block edges inside the rays' band and
    the solve's stencils: 2 x 2 MeshBlocks across (x2, x3; cs: 2 along x1, 6 panels),
    MeshBlocks smaller than the band, 4 ranks; g = 'lay':
    sp on 2:1 lateral layers with
    two rows per layer (the interface hand-overs).  The time-dependent rays, SDIRK2 and
    lean with its chord walk are the deck's defaults.  finite: no NaN in any run.
    With a pool first bits' run with all settings on (all_on; the layered one: geo_layer_sp's)
    and one that goes on from its file with 1e300 (together).  sp, cs: cut_edge too (a box has
    no ray cut)."""
    def joint():
        if g == 'lay':
            one, al = rows_on(c, 'sp')
        else:
            one, al = all_on(c, g)
        return [(al, one, False), (go_on(c, al, 'all_big', ranks=4, **BIG), one, True)] + (
            small_blocks(c, g, 'nan', 'big') if g in BITS_B else [])
    arms = ['blocks', 'ranks'] + ['band_past_block']*(g in BITS_B)
    out = dict({'finite': True}, **together(
        c, [a + '_' + p for a in arms for p in POISON], joint,
        lambda q: poison_alone(q, g)))
    return dict(out, **cut_edge(c, g)) if g in ('sp', 'cs') else out


def cut_edge(c, g):
    """the ray cut and the lines' first shell on a rank's border, poisoned: ray_cut_restart's
    front (an opaque wedge, light from its top) on 32 x 16 x 16 cells, 4 steps, one
    MeshBlock against 4 along x1 on 4 ranks (cut_edge_nan, _big: bitwise).  cut_on_edge: how
    often the cut moves to shell 24, the border of the third and fourth, after step 0;
    lines_from: the lines' first shell, 16, the border of the second and third.  cs:
    x1_blocks_cs's open shell, whose cut stays at shell 8 (cut_shell), one MeshBlock a panel
    against 2 along x1, whose border it is, on 4 ranks (on two panels a rank's border)"""
    deck, m = 'bath_uniform.athinput', 8
    o = {**SHUT, 'mesh/nx1': 32, 'meshblock/nx1': 32, 'mesh/nx2': 16, 'mesh/nx3': 16,
         'meshblock/nx2': 16, 'meshblock/nx3': 16, 'mesh/use_polar_boundary': 'false',
         'mesh/ix2_bc': 'periodic', 'mesh/ox2_bc': 'periodic', 'mesh/x2min': PI/2 - 0.8,
         'mesh/x2max': PI/2 + 0.8, 'mesh/x3max': 2.0, 'mesh/layout_invariant_mode': 'tile',
         'mesh/layout_tile': 8, 'mesh/layout_tile_x1': 8, 'mesh/use_grid_stretch_r': 'true',
         'mesh/f_stretch_r': -np.log(5.0/3.0), 'rad_vet/verbose': 1, 'rad_vet/kappa_s': 0.42,
         'rad_vet/ray_cut_pad': 9, 'rad_vet/implicit_ebath_x1max': 3.0,
         'rad_vet/implicit_cfl': 5, 'time/nlim': 4}
    if g == 'cs':
        deck = 'shell_cs.athinput'
        o = {'time/nlim': 4, 'mesh/layout_tile_x1': 8, 'rad_vet/implicit_bc_x1max': 'marshak',
             'rad_vet/ray_cut_r': 1.0, 'rad_vet/ray_cut_pad': 1, 'rad_vet/verbose': 1}
    a = c.run(deck, 'cut_one', o)
    ds = [c.run(deck, 'cut_' + p, dict(o, **{
        'meshblock/nx1': m, 'rad_vet/dbg_poison': p}), ranks=4) for p in POISON]

    def diff(d):
        try:
            return vett.compare_now(a, d)[1]
        except RuntimeError as e:   # (a poisoned read stopped the run)
            print('geo_poison cut_edge: %s' % e)
            return float('inf')

    def told(what):
        return re.findall(what, open(os.path.join(a, 'run.log')).read())
    out = {'cut_edge_' + p: pool.later(lambda d=d: diff(d)) for p, d in zip(POISON, ds)}
    if g == 'cs':
        return dict(out, cut_shell=int(told(r'CLEAN ray cut cycle \d+ shell \S+ -> (\d+)')[-1]))
    out['cut_on_edge'] = len(told(r'CLEAN ray cut cycle [1-9]\d* shell \d+ -> 24 '))
    out['lines_from'] = int(told(r'ray_lc: .* from shell (\d+) up')[0])
    return out


def poison_alone(c, g):
    """geo_poison, each layout and poison in a run of its own"""
    gg = 'sp' if g == 'lay' else g
    n = BITS_N[gg]
    if g == 'lay':
        lays = lay_rows('sp')
        arms = {'blocks': (lays, 1, 0), 'ranks': (lays, 4, 0)}
    else:
        o = {'cs': {'meshblock/nx1': n//2}}.get(g, {'meshblock/nx2': n//2,
                                                    'meshblock/nx3': n//2})
        arms = {'blocks': (o, 1, 0), 'ranks': (o, 4, 0)}
        if gg in BITS_B:
            nb, m = BITS_B[gg]
            arms['band_past_block'] = ({'mesh/layout_tile': m, 'meshblock/nx2': m,
                                        'meshblock/nx3': m}, 1, nb)
    specs = []
    for a, (o, r, nn) in arms.items():
        for p in ('off',) + POISON:
            ov = dict(o, **({} if p == 'off' else {'rad_vet/dbg_poison': p}))
            specs.append(('geo_objects.athinput', '%s_%s' % (a, p), ov, r, nn))
    out, dirs = {'finite': True}, {}

    def one(sp):
        dk, tag, ov, r, nn = sp
        try:
            return tag, bits_run(c, gg, tag, ov, n=nn, ranks=r, wait=True)
        except RuntimeError as e:   # (a poisoned read can stop the run: no result)
            print('geo_poison %s: %s' % (tag, e))
            return tag, None

    import concurrent.futures as cf
    with cf.ThreadPoolExecutor(arms_at_once()) as ex:
        for tag, d in ex.map(one, specs):
            dirs[tag] = d
    for a in arms:
        base = dirs[a + '_off']
        for p in POISON:
            d = dirs[a + '_' + p]
            ok = base is not None and d is not None
            out['%s_%s' % (a, p)] = (vett.compare_dirs(base, d)[1] if ok
                                     else float('inf'))
            if d is not None:
                out['finite'] = out['finite'] and bool(np.all(np.isfinite(
                    vett.last_bin(d, 'vet')['vet_e'])))
    return out


def noise(c, g='sp', n=64, steps=48):
    """the layout gate at production-like resolution (a dependence on the layout may
    grow from round-off only at N >= 256): bits' two spheres on n cells across, steps
    steps of SDIRK2 with the time-dependent rays (lean and its chord walk: the defaults),
    one MeshBlock against 2 x 2 across (x2, x3; cs: 2 along x1, 6 panels) on 4 ranks, both
    in tile mode (tiles of n/2): bitwise; a layout-dependent read anywhere seeds a
    difference that the stage extrapolation grows. diff_mid: the same pair at half the
    steps (a growing difference shows as diff_mid << diff), from the runs' dumps there."""
    o = {'cs': {'meshblock/nx1': n//2}}.get(g, {'meshblock/nx2': n//2,
                                                'meshblock/nx3': n//2})
    t = {'time/nlim': steps, 'output1/dcycle': steps//2, 'output2/dcycle': steps//2}
    a, b = bits_run(c, g, 'one', t, n=n), bits_run(c, g, 'np4', dict(t, **o), n=n, ranks=4)
    mid = [[vett.bins(d, v)[1] for v in ('vet', 'hydro_w')] for d in (a, b)]
    if {vett.read_bin(f)['cycle'] for f in mid[0] + mid[1]} != {steps//2}:
        raise RuntimeError('geo_noise: no dump at half the steps')   # (start, middle, end)
    return {'diff_mid': max(vett._bin_diff(*q)[0] for q in zip(*mid)),
            'diff': vett.compare_dirs(a, b, last_only=True)[1],
            'finite': bool(np.all(np.isfinite(vett.last_bin(b, 'vet')['vet_e'])))}


def ranks_own(c):
    """bits' run on a narrow wedge whose phi width (0.5 rad) is no multiple of the ray
    set's spacing, one MeshBlock across it, its own neighbour, and two along theta: 1
    rank against 2 (both pairs of walls turn the rays; a wall point's table is shared by
    cells of both blocks)"""
    p, n = float(np.arctan2(CENTRE[1], CENTRE[0])), BITS_N['sp']
    o = {'mesh/x3min': p - 0.25, 'mesh/x3max': p + 0.25, 'mesh/nx3': n//2,
         'meshblock/nx3': n//2, 'meshblock/nx2': n//2}
    a, b = [bits_run(c, 'sp', 'np%d' % q, o, ranks=q) for q in (1, 2)]
    return {'ranks': vett.compare_dirs(a, b, last_only=True)[1]}


# ---- a diffusing pulse in thick gas, at rest and advected ------------------------------
PULSE = dict(w=0.15, r0=1.5, a=0.5, bg=1.0e-3, s=1.0)   # (s: 2 D t / w^2 at the end)


def pulse_keys(g, n, chi, steps, beta=0.0, lay=False):
    """geo_pulse.athinput on geometry g, n cells along x1, opacity chi per length, gas
    speed beta c at r0 (cs: turning about (1,-1,0), the pattern's axis the vertex); lay:
    2:1 layers, interfaces at 1.33 and 1.67."""
    t = PULSE['s']*PULSE['w']**2*3.0*chi/2.0
    o = {'mesh/nx1': n, 'meshblock/nx1': n, 'time/tlim': t, 'time/dt_fixed': t/steps,
         'problem/gas_rho': chi/1.0e-6, 'problem/width': PULSE['w']}
    if g == 'cart':
        for d in '123':
            o.update({'mesh/x%smin' % d: 1.0, 'mesh/x%smax' % d: 2.0, 'mesh/nx' + d: n,
                      'mesh/ix%s_bc' % d: 'periodic', 'mesh/ox%s_bc' % d: 'periodic',
                      'meshblock/nx' + d: n})
        o.update({'mesh/use_spherical_polar': None, 'mesh/use_polar_boundary': None,
                  'rad_vet/implicit_bc_x1min': 'periodic',
                  'rad_vet/implicit_bc_x1max': 'periodic',
                  'rad_vet/implicit_flux_x1min': None})
        o.update({'problem/' + k: None for k in ('gas_temp', 'e_out', 'e_amp', 'r0',
                                                 'width', 'lat_amp')})
        o.update({'problem/vet_test': 'thick_pulse', 'problem/gas_eint': 1.0,
                  'problem/pulse_width': PULSE['w'], 'problem/pulse_bg': PULSE['bg'],
                  'problem/gas_vx': beta})
        for d in 'xyz':
            o['problem/pulse_%s0' % d] = PULSE['r0']
    else:
        if g == 'sp':
            o.update({'mesh/nx2': n, 'meshblock/nx2': n, 'mesh/nx3': 2*n,
                      'meshblock/nx3': n, 'problem/lat_l2': 1.0})   # (2 blocks: poles)
        else:
            for d in '23':
                o.update({'mesh/nx' + d: 2*n//3, 'meshblock/nx' + d: 2*n//3,
                          'mesh/x%smin' % d: -1.0, 'mesh/x%smax' % d: 1.0,
                          'mesh/ix%s_bc' % d: 'panel', 'mesh/ox%s_bc' % d: 'panel'})
            o.update({'mesh/use_spherical_polar': None, 'mesh/use_polar_boundary': None,
                      'mesh/use_cubed_sphere': 'true', 'problem/lat_l': 1,
                      'problem/lat_axis': 'vertex'})
        if beta:
            o.update({'problem/gas_rot': beta/PULSE['r0'],
                      'problem/gas_rot_axis': '1,-1,0'})
    if lay:
        m = {'cart': (n//2, n//2), 'sp': (n//2, n//2), 'cs': (n//3, n//3)}[g]
        o.update({'mesh/layer_f': '2:1:2', 'meshblock/nx1': n//3,
                  'mesh/layer_x1': '%r:%r' % (4/3, 5/3), 'mesh/layout_tile_x1': n//3,
                  'mesh/layout_invariant_mode': 'tile', 'mesh/layout_tile': m[0],
                  'meshblock/nx2': m[0], 'meshblock/nx3': m[1]})
    return o, t


def radial_modes(r, chi, t, n=1600, nt=400):
    """the l = 0 and l = 1 parts of the pulse at time t at the radii r: the 1-D
    diffusion equation, no flux below, an open Marshak wall above (E = 0 at 2/(3 chi)
    beyond it), Crank-Nicolson on a fine grid"""
    f = 1.0 + np.arange(n + 1)/n
    x, v, d = 0.5*(f[1:] + f[:-1]), (f[1:]**3 - f[:-1]**3)/3, 1.0/(3.0*chi)
    k = d*f[1:-1]**2*n
    out = []
    for el in (0, 1):
        e = np.exp(-((x - PULSE['r0'])/PULSE['w'])**2) + PULSE['bg']
        a = np.append(0.0, k)
        c = np.append(k, d*4.0/(0.5/n + 2.0/(3.0*chi)))
        b = a + c + el*(el + 1)*d/n
        h = 0.5*t/nt
        lo, di, up = -h*a/v, 1 + h*b/v, -h*c/v
        cp = np.zeros(n)
        cp[0] = up[0]/di[0]
        mm = np.zeros(n)
        mm[0] = 1.0/di[0]
        for i in range(1, n):
            mm[i] = 1.0/(di[i] - lo[i]*cp[i-1])
            cp[i] = up[i]*mm[i]
        for _ in range(nt):
            q = (2 - di)*e
            q[1:] -= lo[1:]*e[:-1]
            q[:-1] -= up[:-1]*e[1:]
            q[0] *= mm[0]
            for i in range(1, n):
                q[i] = (q[i] - lo[i]*q[i-1])*mm[i]
            for i in range(n - 2, -1, -1):
                q[i] -= cp[i]*q[i+1]
            e = q
        out.append(np.interp(r, x, e))
    return out


def pulse_exact(g, n, chi, t, beta):
    """E of the pulse at the cell centres, the gas velocity carrying the pattern"""
    if g == 'cart':
        x = 1.0 + (np.arange(n) + 0.5)/n
        s2 = PULSE['w']**2 + 4.0*t/(3.0*chi)

        def part(y, v):
            d = (y - PULSE['r0'] - v*t + 0.5) % 1.0 - 0.5
            return sum(np.exp(-(d + q)**2/s2) for q in (-1, 0, 1))
        p = part(x, 0.0)
        e = p[:, None, None]*p[None, :, None]*part(x, beta)[None, None, :]
        return e*(PULSE['w']**2/s2)**1.5 + PULSE['bg'], np.ones(e.shape)
    f = 1.0 + np.arange(n + 1)/n
    r = 0.75*(f[1:]**4 - f[:-1]**4)/(f[1:]**3 - f[:-1]**3)
    u, ax, rot, w = directions_of(g, n, True)
    al = beta/PULSE['r0']*t
    ax = ax*np.cos(al) + np.cross(rot, ax)*np.sin(al)
    e0, e1 = radial_modes(r, chi, t)
    return (e0 + PULSE['a']*(u @ ax)[..., None]*e1,
            w[..., None]*(f[1:]**3 - f[:-1]**3))


def directions_of(g, n, weight=False):
    """the cells' rhat (x3, x2), the pattern's axis, the gas's rotation axis (and the
    cells' solid angles, in a common unit)"""
    if g == 'sp':
        th = PI*np.arange(n + 1)/n
        tv = (np.sin(th[1:]) - th[1:]*np.cos(th[1:]) - np.sin(th[:-1]) +
              th[:-1]*np.cos(th[:-1]))/(np.cos(th[:-1]) - np.cos(th[1:]))
        p, q = np.meshgrid(PI*(np.arange(2*n) + 0.5)/n, tv, indexing='ij')
        u = np.stack([np.sin(q)*np.cos(p), np.sin(q)*np.sin(p), np.cos(q)], -1)
        w = np.broadcast_to(np.cos(th[:-1]) - np.cos(th[1:]), p.shape)
        ax, rot = np.array([0.0, 0.0, 1.0]), np.array([1.0, 0.0, 0.0])
    else:
        m = 2*n//3
        y = np.tan(PI/4*(2*(np.arange(m) + 0.5)/m - 1))
        b, a = np.meshgrid(y, y, indexing='ij')
        q = (PANEL[:, None, None, 0]*a[None, ..., None] +
             PANEL[:, None, None, 1]*b[None, ..., None] + PANEL[:, None, None, 2])
        d2 = (q**2).sum(-1)
        w = (((1 + a**2)*(1 + b**2))/d2**1.5).reshape(6*m, m)
        u = (q/np.sqrt(d2)[..., None]).reshape(6*m, m, 3)
        ax, rot = np.ones(3)/3**0.5, np.array([1.0, -1.0, 0.0])/2**0.5
    return (u, ax, rot, w) if weight else (u, ax, rot)


def pulse(c, g, n=24, steps=48):
    """the diffusing pulse (40 optical depths a cell, its variance doubles), without and
    with 2:1 layers (_lay).  rest: L1 and total E against the diffusion equation (sp: the
    full sphere with its poles).  moved: carried by the gas 4 cells along x1 (cart), by a
    rigid turn of 2 cells about z (sp): L1 against the same pulse at rest, shifted; cs: by
    gas turning 0.1 rad about (1,-1,0), over panel edges: turn, the angle of the pattern's
    dipole over the gas's, minus 1 (free gas leaves its circle by 0.5 % of r)."""
    out, chi = {}, 40.0*n
    end = PULSE['s']*PULSE['w']**2*1.5*chi
    turn = {'cart': 4.0/n, 'sp': 2*PI/n*PULSE['r0'], 'cs': 0.1*PULSE['r0']}[g]
    azi = {'problem/lat_l2': 0.0, 'problem/lat_l3': 1.0,      # (sp: 1 + a cos phi)
           'problem/gas_rot_axis': '0,0,1'} if g == 'sp' else {}
    if g == 'cs':   # (the advect solver of kinematic gas breaks down over a panel edge)
        azi = {'time/evolution': 'dynamic', 'hydro/rsolver': 'hllc',
               'problem/gas_temp': 1.0e-4}

    def one(c, tag, beta, lay, over):
        o, t = pulse_keys(g, n, chi, steps, beta, lay)
        d = c.run('geo_pulse.athinput', tag, dict(o, **over))
        return vett.last_bin(d, 'vet')['vet_e'], t

    def l1(a, b, w, lay):
        """L1 of a - b (layers: of the means over 2 x 2 lateral cells, the coarse cell)"""
        a, b = a*w, b*np.ones(a.shape)*w
        if lay:
            a, b = [q[:, 0::2] + q[:, 1::2] for q in (a, b)]
            a, b = [q[0::2] + q[1::2] for q in (a, b)]
        return float(np.abs(a - b).sum()/b.sum())
    lays = (('', False), ('_lay', True))
    tags = [(q + s, b, lay, o) for s, lay in lays for q, b, o in (
        ('rest', 0.0, {}), ('moved', turn/end, azi)) + (
            (('azi', 0.0, azi),) if g == 'sp' else ())]
    got = dict(zip([q[0] for q in tags], c.par(*[
        functools.partial(one, tag=q, beta=b, lay=lay, over=o) for q, b, lay, o in tags])))
    for s, lay in lays:
        e, t = got['rest' + s]
        ex, w = pulse_exact(g, n, chi, t, 0.0)
        out['L1_rest' + s] = l1(e, ex, w, lay)
        out['total_rest' + s] = float((e*w).sum()/(ex*w).sum() - 1.0)
        m = got['moved' + s][0]
        if g == 'cart':
            ex = np.roll(e, 4, 2)
        elif g == 'sp':
            ex = np.roll(got['azi' + s][0], 2, 0)
        else:
            u, ax, rot = directions_of(g, n)
            d = np.einsum('kji,kj...->...', m*w, u)
            out['turn' + s] = float(np.arctan2(d @ np.cross(rot, ax), d @ ax) /
                                    np.arctan(0.1) - 1.0)
            continue
        out['L1_moved' + s] = l1(m, ex, w, lay)
    return out


# tight solves: the budget's tolerance (newton_conv_max) far below the time error, so a
# test's error is the scheme's, not the solve's
TIGHT = {'rad_vet/newton_conv_max': 1e-12, 'rad_vet/newton_tol': 1e-13,
         'rad_vet/solver_tol': 1e-14}

# few lines, where their number does not matter: 2 rings of 4 directions from the base
# (a box: all its lines; opaque gas there: the digits of 144), and on a shell the fewest
# lines that miss the base
FEW = {'rad_vet/ray_lc_nc': 2, 'rad_vet/ray_lc_npsi': 4}
FEW_ALL = dict(FEW, **{'rad_vet/ray_lc_ang': 1.0, 'rad_vet/ray_lc_nta': 4})

# the weight w of the kinetic share held in every face: thresholds c0, c1 far outside its
# measure's 0 ... 1 (w = smoothstep((g - c0)/(c1 - c0))); wn: natural, between 0 and 1
HOLD = {'w0': (2.0, 3.0), 'w03': (-363257491.09, 636742508.91), 'w1': (-3.0, -2.0),
        'wn': (0.0, 0.3)}


def time_w(c, g, n=12, ms=(64, 128, 256, 512), hold=None):
    """order in time of moving gas that the light pushes, with the kinetic share of the
    face flux held at 0, 0.3, 1 and natural between 0 and 1: deck D's numbers on the pulse
    (33 depths over its length, gas pressure = background radiation, v to 0.05 c), over
    T = 1/8, dt T/64 ... T/512 (no rung redoes its first step's closure: that switch bends the
    ladder); successive differences of E, F_r (cart: F_x), T and v_r.  Few lines: as
    order_time_w.  --jobs runs at once."""
    o, _ = pulse_keys(g, n, 8.0, 1)
    o.update(TIGHT)
    o.update({'problem/gas_rho': 10.0, 'rad_vet/kappa_p': 0.08, 'rad_vet/kappa_s': 3.2,
              'rad_vet/arad': 1.0e7, 'time/evolution': 'dynamic', 'hydro/rsolver': 'hllc',
              'time/tlim': 0.125, 'output7/file_type': 'bin', 'output7/variable':
              'hydro_w', 'output7/dt': 1.0e30, 'output7/bin_double': 'true'})
    if g == 'cart':
        # (2 sweeps of the periodic x1 leave the rays' far light open in thin gas)
        o.update({'problem/gas_eint': 0.15, 'problem/pulse_bg': 0.1})
    else:
        o.update({'problem/gas_temp': 0.01, 'problem/e_out': 0.1,
                  'mesh/ix1_bc': 'outflow',
                  'rad_vet/implicit_bc_x1min': 'marshak',
                  'rad_vet/implicit_flux_x1min': None,
                  'rad_vet/implicit_ebath_x1min': 0.1,
                  'rad_vet/implicit_ebath_x1max': 0.1})
    o.update(FEW if g == 'cart' else FEW_ALL)
    ws = [hold] if hold else list(HOLD)
    ds = c.runs([('geo_pulse.athinput', '%s_%d' % (w, m), dict(o, **{
        'rad_vet/closure_w_c0': HOLD[w][0], 'rad_vet/closure_w_c1': HOLD[w][1],
        'time/dt_fixed': 0.125/m}), {}) for m in reversed(ms) for w in ws], c.jobs)
    out = {'cycles': 0}
    for i, w in enumerate(ws):
        f = []
        for m, d in zip(ms, ds[i::len(ws)][::-1]):
            v, h = vett.last_bin(d, 'vet'), vett.last_bin(d, 'hydro_w')
            out['cycles'] += int(v['cycle'] != m)
            f.append({'E': v['vet_e'], 'F': v['vet_f1'], 'T': h['eint']/h['dens'],
                      'v': h['velx']})
        for q in f[0]:
            e = [float(np.abs(a[q] - b[q]).sum()/np.abs(b[q]).sum())
                 for a, b in zip(f, f[1:])]
            out['err_%s_%s' % (q, w)] = e
            out['order_%s_%s' % (q, w)] = [float(np.log2(a/b)) for a, b in zip(e, e[1:])]
    return out


def steady(c, g, n=12):
    """steady light of gas at rest does not depend on the time step: thin gas with a
    lateral pattern of density and temperature (cart: 1 + 0.9 sin(2 pi y); sp, cs: every
    4th cell a fifth as dense), w held at 0, 32 light crossings at dt = 1 and 1/2 (12 and
    6 cells a step).  dE: the largest difference of E over its mean; acts: the faces whose
    diffusion branch sits at c E (the old cut of its memory alone, face_flux_bound =
    memory: dE 2e-3 to 2e-2)."""
    o, _ = pulse_keys(g, n, 5.0, 1)
    o.update(TIGHT)
    o.update({'problem/gas_rho': 1.0e11, 'rad_vet/kappa_p': 2.5e-11, 'rad_vet/kappa_s':
              2.5e-11, 'rad_vet/gas_feedback': 'false', 'rad_vet/arad': 1.0e23,
              'rad_vet/rays_td_init': 'static', 'time/tlim': 32.0,
              'rad_vet/closure_w_c0': 2.0, 'rad_vet/closure_w_c1': 3.0})
    if g == 'cart':
        # (the slab's own 64-ray set, named: its lateral pattern brings faces to the
        # bound c E, which is what this test holds; the lean 126 set at this pattern
        # leaves every face below it, acts 0, dE 5.8e-11)
        o.update({'problem/gas_eint': 1.5e5, 'problem/pulse_bg': 0.1, 'problem/gas_lat':
                  0.9})
    else:
        o.update({'problem/gas_temp': 1.0e-6, 'problem/gas_teq': 'true',
                  'problem/lat_amp': 0.9, 'problem/e_out': 0.1, 'mesh/ix1_bc': 'outflow',
                  'problem/rho_step_lat': 0.2, 'problem/rho_step_dir': 2,
                  'problem/rho_step_n': 4, 'rad_vet/implicit_bc_x1min': 'marshak',
                  'rad_vet/implicit_flux_x1min': None,
                  'rad_vet/implicit_ebath_x1min': 0.1,
                  'rad_vet/implicit_ebath_x1max': 0.1})
    ds = c.runs([('geo_pulse.athinput', 'dt%g' % dt, dict(o, **{'time/dt_fixed': dt}),
                  {}) for dt in (1.0, 0.5)])
    a, b = [vett.last_bin(d, 'vet')['vet_e'] for d in ds]
    with open(ds[1] + '/run.log', errors='replace') as fp:
        acts = int(re.findall(r'kmem (\d+)', fp.read())[-1])
    out = {'dE': float(np.abs(a - b).max()/b.mean())}
    # (kmem: faces on the old memory diffusion branch at c E; the lines never reach it)
    out['kmem'] = acts
    return out


def diffusion_cart(c, taus=(1.0, 10.0, 100.0, 1000.0), n=32, nl=4, steps=4):
    """the thick diffusion limit of the rays on a Cartesian slab: a static, purely absorbing
    slab (kappa_p = chi, rho 1, the gas held: kinematic, no feedback) whose arad T^4 = B is
    linear in x1, B = 1 at x1min to 2 at x1max (rad_vet_beam marshak, problem/b_x1max),
    Marshak baths at the boundary B, nl x nl cubic cells across x2, x3 (periodic), the
    slab's 126 set, started at the exact state.  For linear B the transport solution is exact at
    every tau: I = B - mu dB/dx/chi, so E = J = B and the flux F/c = -dB/dx/(3 chi) =
    -dE/dx/(3 chi) (sum w mu^2 = 1/3 exactly for the Gauss-Legendre mu set).  Per
    tau_cell, over the middle half of x1 (DiffSlabHist, the run's user history: no dumps):
      Fb_tau = the rays' booked x1 face sums / -dB/dx/(3 chi) (1 exact),
      Fm_tau = the same over -dE/dx/(3 chi) of the run's E (least squares),
      Fr_tau = the F rows' F/c over -dB/dx/(3 chi),
      EB_tau / EJ_tau = rms (E/B - 1) / rms (E/J_rays - 1).
    Bound (physical, no fit): the band is n/4 cells = tau_b = n tau_cell/4 optical depths
    from either bath, whose isotropic inflow lacks the exact mu dB/dx/chi part: its flux
    error decays as 3 E_4(tau_b) < 3 e^-tau_b relative; the pairs' exit-anchored linear S
    and the conservative face slopes are exact for linear S, so the rest is round-off: the
    rays' S stored in float (ln S, 2^-24) moves dS/dx by <= 2^-24 n B/dB ~ 1e-5 relative.
    dF = |F - 1| <= 3 e^-tau_b + 1e-4; E/B and E/J rms <= 1e-5 (float J, 2^-24 ~ 6e-8,
    and the bath tail of J, ~ e^-tau_b dB/(chi B))."""
    h = 1.0/n
    out = {}
    specs = []
    for tau in taus:
        chi = tau/h
        o = {'mesh/nx1': n, 'meshblock/nx1': n, 'mesh/nx2': nl, 'meshblock/nx2': nl,
             'mesh/nx3': nl, 'meshblock/nx3': nl, 'mesh/x2min': -0.5*nl*h,
             'mesh/x2max': 0.5*nl*h, 'mesh/x3min': -0.5*nl*h, 'mesh/x3max': 0.5*nl*h,
             'mesh/ix3_bc': 'periodic', 'mesh/ox3_bc': 'periodic', 'mesh/layout_tile': nl,
             'time/evolution': 'kinematic', 'hydro/rsolver': 'advect',
             'rad_vet/kappa_p': chi, 'rad_vet/kappa_s': 0.0, 'rad_vet/vet_scatter': 'false',
             'rad_vet/arad': 1.0, 'rad_vet/gas_feedback': 'false',
             'rad_vet/implicit_ebath_x1min': 1.0, 'rad_vet/implicit_ebath_x1max': 2.0,
             'problem/gas_temp': 1.0, 'problem/b_x1max': 2.0, 'problem/user_hist': 'true',
             'time/dt_fixed': 1.0, 'time/tlim': 1.0e30, 'time/nlim': steps,
             'output1/file_type': 'hst', 'output1/variable': None,
             'output1/bin_double': None, 'output1/dt': None, 'output1/dcycle': 1,
             'output1/data_format': '%24.16e'}
        specs.append(('rad_marshak.athinput', 't%g' % tau, o, {}))
    ds = c.runs(specs, at_once=4)
    for tau, d in zip(taus, ds):
        chi = tau/h
        lab, a = vett.read_hst(os.path.join(d, 'mw.user.hst'))
        v = dict(zip(lab, a[-1]))
        hx = -1.0/(3.0*chi)   # (dB/dx = 1)
        nc, nf = v['nc'], v['nf']
        dedx = (nc*v['sxE'] - v['sx']*v['sE'])/(nc*v['sxx'] - v['sx']**2)
        hb = v['sH']/nf
        out['Fb_%g' % tau] = float(hb/hx)
        out['Fm_%g' % tau] = float(hb/(-dedx/(3.0*chi)))
        out['Fr_%g' % tau] = float(v['sF']/nc/hx)
        out['EB_%g' % tau] = float(np.sqrt(v['sEB']/nc))
        out['EJ_%g' % tau] = float(np.sqrt(v['sEJ']/nc))
        tb = 0.25*n*tau
        out['tolF_%g' % tau] = float(3.0*np.exp(-tb) + 1.0e-4)
        for q in ('Fb', 'Fm', 'Fr'):
            out['d%s_%g' % (q, tau)] = abs(out['%s_%g' % (q, tau)] - 1.0)
    out['dF_over_tol'] = max(out['d%s_%g' % (q, t)]/out['tolF_%g' % t]
                             for q in ('Fb', 'Fm', 'Fr') for t in taus)
    out['EBJ_max'] = max(max(out['EB_%g' % t], out['EJ_%g' % t]) for t in taus)
    return out



def diffusion_exp(c, cases=((0.3, 32, 0.01), (1.0, 10, 0.1)), nl=4, steps=4, b1=100.0):
    """the photosphere's S slope: diffusion_cart's absorbing
    slab with chi = chi0 e^-x/H cell-constant (rho = r^i per cell, r = e^-h/H, the gas held)
    and B = arad T^4 linear in the cells' optical depth from x1min (problem/b_hrho;
    rad_vet_tests DiffSlabHist), B = 1 at x1min to b1 at x1max.  Per case (h/H, n cells,
    tau of the top cell): the top is thin, the bottom tau_cell 1e2-1e3.  For S linear in
    tau the transport solution is I = B - mu dB/dtau wherever both baths are optically far,
    so every x1 face at >= 13 optical depths from both baths (the baths' isotropic inflow:
    flux error 3 E_4(tau) < 7e-6 each) books F/c = -dB/dtau/3 exactly.  Today's S (one S
    per face, interpolated in optical depth, the cell linear in tau between its faces) is
    exact for linear S at every tau_cell and chi contrast; the old one (centre differences
    over the own width and chi, each cell's own face S) booked 1.2x at tau_cell 4 and grew
    like tau_cell (13x at 150).  Bound (physical, no fit): float S (ln S,
    2^-24 per cell: the face slope 2^-23 B/(dB/dtau tau_cell)) and float rays (2^-24 B on
    sum w |mu| = 1/2 against F = dB/dtau/3): dv = 2^-23 b1/(bs tau_min) + 1.5 2^-24 b1/bs
    + 1.4e-5 for the rms and the max (svm^(1/8)) over those faces.  Reported: mean tau_cell
    of the gated faces, nv; Fr (F rows) and EB over diffusion_cart's middle band."""
    out = {}
    specs = []
    for hH, n, ttop in cases:
        h = 1.0/n
        r = np.exp(-hH)
        chi0 = ttop/(h*r**(n - 1))
        o = {'mesh/nx1': n, 'meshblock/nx1': n, 'mesh/nx2': nl, 'meshblock/nx2': nl,
             'mesh/nx3': nl, 'meshblock/nx3': nl, 'mesh/x2min': -0.5*nl*h,
             'mesh/x2max': 0.5*nl*h, 'mesh/x3min': -0.5*nl*h, 'mesh/x3max': 0.5*nl*h,
             'mesh/ix3_bc': 'periodic', 'mesh/ox3_bc': 'periodic', 'mesh/layout_tile': nl,
             'time/evolution': 'kinematic', 'hydro/rsolver': 'advect',
             'rad_vet/kappa_p': chi0, 'rad_vet/kappa_s': 0.0, 'rad_vet/vet_scatter': 'false',
             'rad_vet/arad': 1.0, 'rad_vet/gas_feedback': 'false',
             'rad_vet/implicit_ebath_x1min': 1.0, 'rad_vet/implicit_ebath_x1max': b1,
             'problem/gas_temp': 1.0, 'problem/b_x1max': b1, 'problem/b_hrho': h/hH,
             'problem/user_hist': 'true',
             'time/dt_fixed': 1.0, 'time/tlim': 1.0e30, 'time/nlim': steps,
             'output1/file_type': 'hst', 'output1/variable': None,
             'output1/bin_double': None, 'output1/dt': None, 'output1/dcycle': 1,
             'output1/data_format': '%24.16e'}
        specs.append(('rad_marshak.athinput', 'e%g' % hH, o, {}))
    ds = c.runs(specs, at_once=2)
    worst = 0.0
    for (hH, n, ttop), d in zip(cases, ds):
        h = 1.0/n
        r = np.exp(-hH)
        c0dx = ttop/r**(n - 1)
        ttot = c0dx*(1.0 - r**n)/(1.0 - r)
        bs = (b1 - 1.0)/ttot
        tf = c0dx*(1.0 - r**np.arange(n + 1))/(1.0 - r)
        ok = (tf >= 13.0) & (ttot - tf >= 13.0)
        ok[0] = False
        tmin = min(c0dx*r**i for i in range(1, n + 1) if ok[i]) if ok.any() else 1.0
        lab, a = vett.read_hst(os.path.join(d, 'mw.user.hst'))
        v = dict(zip(lab, a[-1]))
        k = '%g' % hH
        nv = v['nv']
        out['nv_' + k] = float(nv)
        out['tcell_' + k] = float(v['st']/nv) if nv > 0 else 0.0
        out['mean_' + k] = float(v['sv']/nv) if nv > 0 else float('inf')
        out['rms_' + k] = float(np.sqrt(v['sv2']/nv)) if nv > 0 else float('inf')
        out['max_' + k] = float((v['svm']/1.0)**0.125) if nv > 0 else float('inf')
        out['Fr_' + k] = float(v['sF']/v['nc']/(-bs/3.0))
        out['EB_' + k] = float(np.sqrt(v['sEB']/v['nc']))
        tol = 2.0**-23*b1/(bs*tmin) + 1.5*2.0**-24*b1/bs + 1.4e-5
        out['tol_' + k] = float(tol)
        worst = max(worst, out['max_' + k]/tol, out['rms_' + k]/tol)
    out['dF_over_tol'] = worst
    return out

def thick_order(c, g, ns=(12, 24, 48)):
    """space order in optically thick gas with structure in all three directions: the
    pulse at rest, 20 / 10 / 5 optical depths a cell, the time step fixed; every grid
    against the next finer one restricted 2:1; orders of E and F_r (cart: F_x) over
    1.17 < x1 < 1.83 (the open wall's surface layer, 1/960 thick, is not resolved)."""
    sol = {'E': [], 'F': []}
    for n in ns:
        o, _ = pulse_keys(g, n, 240.0, 8)
        v = vett.last_bin(c.run('geo_pulse.athinput', 'n%d' % n, o), 'vet')
        sol['E'].append(v['vet_e'])
        sol['F'].append(v['vet_f1'])

    def half(f):
        for a in range(3):
            f = np.moveaxis(f, a, 0)
            f = np.moveaxis(0.5*(f[0::2] + f[1::2]), 0, a)
        return f
    out = {}
    for k, v in sol.items():
        q = [slice(n//6, n - n//6) for n in ns]
        e = [float(np.abs(v[i] - half(v[i+1]))[..., q[i]].sum() /
                   np.abs(v[i])[..., q[i]].sum()) for i in range(len(ns) - 1)]
        out['err_' + k] = e
        out['order_' + k] = float(np.log2(e[0]/e[1]))
    return out
