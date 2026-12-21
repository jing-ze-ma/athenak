#!/usr/bin/env python3
"""make_graze_ref.py G RUNDIR [N]: geo_graze_G's cache of its exact cell means,
ref/graze_ref_G.npz (geotests.graze_exact reads it; without it, or for another start,
graze computes them itself: the same numbers, minutes slower).

RUNDIR holds a geo_graze_G run (its clump/ and clump_half/ run directories; any binary:
the exact light depends on the grid and the start's chi and source only, kinematic gas
without feedback).  Stored per run: the start's chi and source, the sampled cells q, the
dark ones, the clump's own cells, and graze_ref / trace_mean over them (k 0, ndir 400,
seed 0: graze's defaults).  Run it again when the geo_objects deck, the spheres, the
grid or the exact-light code of graze change.  N: cells across (16; spt 32)."""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import geotests as G  # noqa: E402
import vett  # noqa: E402


def main(g0, rundir, n, k=0, ndir=400, seed=0):
    g = {'sp': 'spf', 'spw': 'sp'}.get(g0, g0)
    e1 = np.array([1.0, 4.0, 4.0]) @ G.frame(g, G.CENTRE)/33**0.5
    gr, z = G.Grid(g, n), {}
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
        z.update({'chi' + tag: chi, 'src' + tag: s, 'q' + tag: q, 'dark' + tag: dark,
                  'own' + tag: own,
                  'ref' + tag: G.graze_ref(gr, chi, s, q, dark, k, ndir, seed),
                  'ro' + tag: G.trace_mean(gr, chi, s, own, G.PATH, k, ndir, seed=seed)})
    f = G.GRAZE_CACHE % g0
    np.savez_compressed(f, k=k, ndir=ndir, seed=seed, **z)
    print(f, ' '.join('%s %s' % (a, np.shape(b)) for a, b in z.items()))


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2],
         int(sys.argv[3]) if len(sys.argv) > 3 else (32 if sys.argv[1] == 'spt' else 16))
