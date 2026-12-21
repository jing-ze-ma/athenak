#!/usr/bin/env python3
"""make_graze_ref.py G RUNDIR [N] [--sens]: geo_graze_G's reference, ref/graze_ref_G.npz
(geotests.graze_exact reads it; without it, or for another start, graze computes it
itself: the same numbers, minutes slower).

The reference (USER 12-20) is the exact light in the CODE's direction set: long
characteristics along ray_jiang_lean's 126 directions (geotests.lean_set) in each cell's
own frame (cell_frames), with the code's weights, as cell means (graze_do: k 0, nsub 24,
seed 0, graze's defaults).

RUNDIR holds a geo_graze_G run (its clump/ and clump_half/ run directories; any binary:
the light depends on the grid and the start's chi and source only, kinematic gas without
feedback).  Stored per run: the start's chi and source, the sampled cells q, the dark
ones, the clump's own cells, the set, and graze_do over them.  Run it again when the
geo_objects deck, the spheres, the grid, the code's direction set or graze change.
N: cells across (16; spt 32).

--sens: the bounds' rule (references.json geo_graze_*): the perfect solver's measures
against the stored reference when perturbed -- other strata (seeds 1, 2), steps of 1/36
cell, the set in float32, the set turned by 0.1 deg about three axes -- printed as JSON,
nothing written (--arm=A[,B]: those arms only)."""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import geotests as G  # noqa: E402
import vett  # noqa: E402


def start(g0, rundir, n):
    """per run tag: (grid, chi, src, q, w, dark, own) as geotests.graze makes them"""
    g = {'sp': 'spf', 'spw': 'sp'}.get(g0, g0)
    e1 = np.array([1.0, 4.0, 4.0]) @ G.frame(g, G.CENTRE)/33**0.5
    gr, out = G.Grid(g, n), {}
    for tag, _, low in G.GRAZE_RUNS:   # (as geotests.graze)
        h = vett.last_bin(os.path.join(rundir, 'clump' + tag), 'hydro_w')
        chi, s = h['dens']*G.KAPPA, (h['eint']/1.5/h['dens'])**4
        q, w = G.sample(gr, chi, G.CENTRE, 0.0, 0.25, 400)
        x = gr.x.reshape(-1, 3)[q]
        bare = G.trace(gr, np.where(s > 0.5, chi, 1e-10), s, x, G.PATH)
        dark = (G.trace(gr, chi, s, x, G.PATH) < low*bare) & (
            ((x - G.CENTRE)*e1).sum(1) > 0)
        own = np.nonzero((chi.ravel() > 1e-3) & (s.ravel() < 0.5))[0]
        if len(own) > 256:
            own = np.sort(np.random.default_rng(5).choice(own, 256, replace=False))
        out[tag] = (gr, chi, s, q, w, dark, own)
    return out


def turn(axis, deg):
    """the rotation by deg about the unit vector axis"""
    a = np.asarray(axis, float)/np.linalg.norm(axis)
    t = np.radians(deg)
    k = np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]])
    return np.eye(3) + np.sin(t)*k + (1 - np.cos(t))*k @ k


def main(g0, rundir, n, k=0, nsub=24, seed=0):
    z = {}
    for tag, (gr, chi, s, q, w, dark, own) in start(g0, rundir, n).items():
        ref, ro = G.graze_do(gr, chi, s, q, dark, own, k, nsub, seed)
        z.update({'chi' + tag: chi, 'src' + tag: s, 'q' + tag: q, 'dark' + tag: dark,
                  'own' + tag: own, 'ref' + tag: ref, 'ro' + tag: ro})
    d, wt = G.lean_set()
    f = G.GRAZE_CACHE % g0
    np.savez_compressed(f, k=k, nsub=nsub, seed=seed, set=np.column_stack([d, wt]), **z)
    print(f, ' '.join('%s %s' % (a, np.shape(b)) for a, b in z.items()))


def sens(g0, rundir, n, only=None):
    zf = np.load(G.GRAZE_CACHE % g0)
    d, wt = G.lean_set()
    arms = {'seed1': dict(seed=1), 'seed2': dict(seed=2), 'nsub36': dict(nsub=36),
            'float32': dict(dset=(d.astype(np.float32).astype(float),
                                  wt.astype(np.float32).astype(float)))}
    for a, ax in (('x', (1, 0, 0)), ('y', (0, 1, 0)), ('z', (0, 0, 1))):
        arms['turn0.1' + a] = dict(turn=turn(ax, 0.1))
    if only:
        arms = {a: b for a, b in arms.items() if a in only.split(',')}
    res = {}
    for tag, (gr, chi, s, q, w, dark, own) in start(g0, rundir, n).items():
        ref, ro = zf['ref' + tag], zf['ro' + tag]
        assert np.array_equal(q, zf['q' + tag]) and np.array_equal(dark, zf['dark' + tag])
        for arm, kw in arms.items():
            kw = dict(dict(k=0, nsub=24, seed=0), **kw)
            y, yo = G.graze_do(gr, chi, s, q, dark, own, **kw)
            full = np.zeros(chi.size)
            full[q], full[own] = y, yo
            m = G.graze_measures(full, full, ref, ro, q, w, dark, own, tag)
            res.setdefault(arm, {}).update(
                {a: round(b, 6) for a, b in m.items() if not a.startswith('cells')})
        print(g0, tag, flush=True)
    print(json.dumps({g0: res}))


if __name__ == '__main__':
    a = [x for x in sys.argv[1:] if not x.startswith('--')]
    nn = int(a[2]) if len(a) > 2 else (32 if a[0] == 'spt' else 16)
    if '--sens' in sys.argv:   # (--arm=A,B: those arms only)
        sens(a[0], a[1], nn, ([x[6:] for x in sys.argv if x.startswith('--arm=')] or
                              [None])[0])
    else:
        main(a[0], a[1], nn)
