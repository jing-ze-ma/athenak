"""make_spots_ref.py [rays [draws]]: ref/star_spots{0..3}.npz, the exact light of star_spots
(spots_ref.cpp, compiled here; the cells constant, linear, and the analytic gas), and how far
it moves with half the rays, another draw and twice the step (draws 2, 3: chi x 100, steps
also no deeper than tau .1)"""
import os
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import geotests as G  # noqa: E402

rays = int(sys.argv[1]) if len(sys.argv) > 1 else 16384
tmp = tempfile.mkdtemp()
exe = os.path.join(tmp, 'ref')
subprocess.check_call(['g++', '-O3', '-march=native', '-ffast-math', '-fopenmp', '-o', exe,
                       os.path.join(HERE, 'spots_ref.cpp')])
for draw in [int(q) for q in sys.argv[2].split(',')] if len(sys.argv) > 2 else range(4):
    f, atm, sp, at, x, tau, chi, s = G.spots_state(draw)
    p = os.path.join(tmp, 'in')
    with open(p, 'wb') as h:
        np.array(G.SPN, 'i4').tofile(h)
        for q in f:
            q.tofile(h)
        np.array(atm + (len(sp),), float).tofile(h)
        np.array(sp, float).tofile(h)
        chi.tofile(h)
        s.tofile(h)

    def light(n, step, seed, rule):
        tl = [str(0.4*step)] if draw > 1 else []
        subprocess.check_call([exe, p, p + '.o', str(n), str(step), str(seed), str(rule)] + tl)
        return np.fromfile(p + '.o').reshape(chi.shape + (4,))
    ref = np.stack([light(rays, 0.25, 1, rule) for rule in (0, 1, 2)])
    np.savez_compressed(G.SPOTS % draw, light=ref.astype('f4'))
    for name, y in (('cells constant', ref[0]), ('cells linear', ref[1]),
                    ('half the rays', light(rays//2, 0.25, 1, 2)),
                    ('another draw', light(rays, 0.25, 2, 2)),
                    ('twice the step', light(rays, 0.5, 1, 2))):
        z = G.spots_score(y, ref[2:], chi, tau, x, at, sp)
        print(draw, '%-15s' % name, ' '.join('%s %.4f' % q for q in z.items()), flush=True)
