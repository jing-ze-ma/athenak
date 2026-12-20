# graze_ideal.py: the independent exact cell means behind the geo_graze bounds (references.json
# geo_graze_*: _about).  usage: python3 -I graze_ideal.py TREE RUNDIR G N TAG (TAG opaque|_half;
# RUNDIR: a kept geo_graze_<G> run directory; N 16, spt 32); env NP workers, SETS, SEEDS.
# Independent of the harness's trace(): cart exact chord lengths (voxel walk), curved
# meshes marched at dr/16; only the grid, the cell lookup and the wall maps are shared.
import sys, os, json
import numpy as np
tree, rdir, g0, n, tsel = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5]
sys.path.insert(0, os.path.join(tree, 'tests', 'vet_clean'))
import vett, geotests as G

def fib(nd, seed):
    k = np.arange(nd) + 0.5
    mu, ph = 1 - 2*k/nd, np.pi*(1 + 5**0.5)*k
    s = np.sqrt(1 - mu**2)
    q, _ = np.linalg.qr(np.random.default_rng(seed).normal(size=(3, 3)))
    return np.stack([s*np.cos(ph), s*np.sin(ph), mu], 1) @ q.T

def dda_cart(gr, chi, src, pts, u0, chunk=2_000_000):
    """mean over u0 of I at pts, rays followed back to the box edge (dark beyond), exact
    chords; chi, src indexed (k, j, i)"""
    nn = np.array([gr.n]*3); lo, dx = gr.lo, gr.dx
    chi3, src3 = chi.reshape(gr.n, gr.n, gr.n), src.reshape(gr.n, gr.n, gr.n)
    npt, nd = len(pts), len(u0)
    out = np.zeros(npt)
    per = max(1, chunk//nd)
    for a in range(0, npt, per):
        P = np.repeat(pts[a:a+per], nd, 0); U = -np.tile(u0, (len(P)//nd, 1))
        own = np.repeat(np.arange(len(P)//nd), nd)
        idx = np.floor((P - lo)/dx).astype(np.int64)
        step = np.where(U > 0, 1, -1)
        with np.errstate(divide='ignore', invalid='ignore'):
            nxt = lo + (idx + (step > 0))*dx
            tmax = np.where(U != 0, (nxt - P)/U, np.inf)
            tdel = np.where(U != 0, dx/np.abs(U), np.inf)
        tr = np.ones(len(P)); I = np.zeros(len(P)); t = np.zeros(len(P))
        alive = np.ones(len(P), bool)
        while alive.any():
            w = np.nonzero(alive)[0]
            ii = idx[w]
            ins = ((ii >= 0) & (ii < nn)).all(1)
            w2 = w[~ins]; alive[w2] = False
            w = w[ins]; ii = idx[w]
            c, s = chi3[ii[:, 2], ii[:, 1], ii[:, 0]], src3[ii[:, 2], ii[:, 1], ii[:, 0]]
            tm = tmax[w]; ax = tm.argmin(1); tn = tm[np.arange(len(w)), ax]
            L = tn - t[w]
            at = np.exp(-c*L)
            I[w] += tr[w]*(1 - at)*s; tr[w] *= at; t[w] = tn
            idx[w, ax] += step[w, ax]; tmax[w, ax] += tdel[w, ax]
            alive[w[tr[w] < 1e-9]] = False
        out[a:a+per] = np.bincount(own, I, per)[:min(per, npt - a)]/nd
    return out

def march(gr, chi, src, pts, u0, nsub=16, smax=G.PATH, chunk=3_000_000):
    """fine marching (steps dr/nsub, midpoint), the harness's own wall maps"""
    ds = gr.dr/nsub
    chi, src = np.append(chi.ravel(), 1e30), np.append(src.ravel(), 0.0)
    npt, nd = len(pts), len(u0); out = np.zeros(npt); per = max(1, chunk//nd)
    for a in range(0, npt, per):
        P = np.repeat(pts[a:a+per], nd, 0); U = -np.tile(u0, (len(P)//nd, 1))
        own = np.repeat(np.arange(len(P)//nd), nd); tr = np.ones(len(P)); acc = np.zeros(len(P))
        ids = np.arange(len(P))
        c = gr.index(P); at = np.exp(-chi[c]*0.5*ds); acc += (1 - at)*src[c]; tr = tr*at
        P = P + ds*U
        for _ in range(int(np.ceil(smax/ds))):
            if gr.g in ('sp', 'spt'):
                G.theta_wrap(P, U, *((np.pi/3, 2*np.pi/3) if gr.g == 'spt' else ()))
            c = gr.index(P); at = np.exp(-chi[c]*ds)
            acc[ids] += tr*(1 - at)*src[c]; tr = tr*at
            go = tr > 1e-9
            if not go.any(): break
            ids, P, U, tr = ids[go], P[go] + ds*U[go], U[go], tr[go]
        out[a:a+per] = np.bincount(own, acc, per)[:min(per, npt - a)]/nd
    return out

_W = {}
def _job(a):
    pts, nd, seed = a
    f = dda_cart if _W['gr'].g == 'cart' else march
    return f(_W['gr'], _W['chi'], _W['src'], pts, fib(nd, seed))

def solve(gr, chi, src, pts, cells, nd_c, nd_m, K):
    """cell means: stratified points (cart: my own jittered K^3 lattice; curved:
    cell_points with K^3 strata, seed 4321), chunks of 200 points each with its own
    direction set, 16 workers"""
    import multiprocessing as mp
    _W.update(gr=gr, chi=chi, src=src)
    rng = np.random.default_rng(4321)
    if gr.g == 'cart':
        g = (np.stack(np.meshgrid(*[np.arange(K)]*3, indexing='ij'), -1).reshape(-1, 3) + 0.5)/K
        P = pts[:, None] + gr.dx*(g[None] + (rng.random((len(pts), len(g), 3)) - 0.5)/K - 0.5)
        own = np.repeat(np.arange(len(pts)), len(g)); P = P.reshape(-1, 3)
    else:
        P, own = G.cell_points(gr, cells, K, 4321)
    perm = rng.permutation(len(P))
    ch = [perm[a:a + 200] for a in range(0, len(P), 200)]
    tasks = [(P[c], nd_m, 500 + i) for i, c in enumerate(ch)]
    with mp.get_context('fork').Pool(int(os.environ.get('NP', '16'))) as p:
        r = p.map(_job, tasks)
    v = np.zeros(len(P))
    for c, x in zip(ch, r):
        v[c] = x
    return None, np.bincount(own, v, len(cells))/np.bincount(own, minlength=len(cells))

import time
g = {'sp': 'spf', 'spw': 'sp'}.get(g0, g0)
e1 = np.array([1.0, 4.0, 4.0]) @ G.frame(g, G.CENTRE)/33**0.5
SETS = [tuple(int(y) for y in x.split(',')) for x in os.environ.get('SETS', '0,400,12').split(';')]
res = {}
for tag, low in (('', 0.5), ('_half', 0.7)):
    if tag != tsel.replace('opaque', ''):
        continue
    d = os.path.join(rdir, 'clump' + tag)
    v, h = vett.last_bin(d, 'vet'), vett.last_bin(d, 'hydro_w')
    gr = G.Grid(g, n); ee = v['vet_e'].ravel(); chi = h['dens']*G.KAPPA; s = (h['eint']/1.5/h['dens'])**4
    jr = G.rays_j(d).ravel()
    q, w = G.sample(gr, chi, G.CENTRE, 0.0, 0.25, 400)
    x = gr.x.reshape(-1, 3)[q]
    bare = G.trace(gr, np.where(s > 0.5, chi, 1e-10), s, x, G.PATH)
    dark = (G.trace(gr, chi, s, x, G.PATH) < low*bare) & (((x - G.CENTRE)*e1).sum(1) > 0)
    own = np.nonzero((chi.ravel() > 1e-3) & (s.ravel() < 0.5))[0]
    if len(own) > 256:
        own = np.sort(np.random.default_rng(5).choice(own, 256, replace=False))
    def met(R, RO, E, J, EO, JO):
        ew, jw, rw = E*w, J*w, R*w
        return {'shade': ew[dark].sum()/rw[dark].sum(), 'EJ': ew[dark].sum()/jw[dark].sum(),
                'clump': (JO - RO).mean()/R.mean(), 'clumpE': (EO - RO).mean()/R.mean(),
                'L1': np.abs(ew - rw).sum()/rw.sum(), 'L1_J': np.abs(jw - rw).sum()/rw.sum()}
    t0 = time.time()
    K = 8 if gr.g == 'cart' else 9
    _, rm = solve(gr, chi, s, x, q, 0, 1000 if gr.g == 'cart' else 400, K)
    _, om = solve(gr, chi, s, gr.x.reshape(-1, 3)[own], own, 0, 500 if gr.g == 'cart' else 200, 6 if gr.g == 'cart' else 7)
    r = {'cells': int(dark.sum()), 'n_own': len(own), 't_indep': time.time() - t0}
    for (npt, nd, ns) in SETS:
        for k in [int(y) for y in os.environ.get('SEEDS', '0,1,2').split(',')]:
            t0 = time.time()
            H = G.graze_ref(gr, chi, s, q, dark, npt, nd, k), G.trace_mean(gr, chi, s, own, G.PATH, npt, nd, ns, seed=k)
            key = '%d_%d_%d_s%d' % (npt, nd, ns, k)
            r['t_' + key] = time.time() - t0
            r['code_vs_' + key] = met(H[0], H[1], ee[q], jr[q], ee[own], jr[own])
            r['ideal_vs_' + key] = met(H[0], H[1], rm, rm, om, om)
    for k in list(r):
        if isinstance(r[k], dict):
            r[k] = {a: float(b) for a, b in r[k].items()}
    res[tag or 'opaque'] = r
    print(tag or 'opaque', json.dumps(r), flush=True)
json.dump(res, open(os.path.join(os.environ.get('OUT', rdir), 'ideal_%s_%s.json' % (g0, tsel)), 'w'), indent=1)
