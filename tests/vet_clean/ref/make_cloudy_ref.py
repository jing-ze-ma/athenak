"""make_cloudy_ref.py [seeds [packets [threads]]]: ref/cloudy_slab.npz, the light of
cloudy_slab by Monte Carlo (cloudy_slab_mc.cpp, compiled here) in the smooth gas (8 times the
cells each way), over the test's cells (light1) and half of them (light2): the volume means of
E, F_r, chi F_r and the chi-weighted mean of E, which a cell of the code holds; err1, err2:
E's standard error over the seeds, relative.  76 seeds of 1e7 packets: 15 minutes on 80 cores."""
import os
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import geotests as G  # noqa: E402

EPS = 0.01


def blobs(seed=3):
    """24 blobs, 6 x 4 over the wedge: x, y, z, width, ln of the factor on chi"""
    g, o, t0, w = np.random.default_rng(seed), [], np.pi/2 - np.pi/60, np.pi/30
    for q in range(24):
        j, k = q % 6, q//6
        t = t0 + w*(j + g.uniform(0.15, 0.85))/6
        p = w*(k + g.uniform(0.15, 0.85))/4
        r = 1.084 - 0.006*g.uniform(-1, 2.3)
        o.append((r*np.sin(t)*np.cos(p), r*np.sin(t)*np.sin(p), r*np.cos(t), 0.009,
                  np.log(30.0 if (j + k) % 2 else 1/30.0)))
    return np.array(o)


if __name__ == '__main__':
    seeds, packets, threads = [int(float(q)) for q in (sys.argv[1:] + ['76', '1e7', '80'][
        len(sys.argv) - 1:])]
    tmp = tempfile.mkdtemp()
    exe, p = os.path.join(tmp, 'mc'), os.path.join(tmp, 'in')
    subprocess.check_call(['g++', '-O3', '-march=native', '-pthread', '-o', exe,
                           os.path.join(HERE, 'cloudy_slab_mc.cpp')])
    bl = blobs()
    f, atm, tau, chi, s = G.cloudy_state(8, bl)
    f8 = f
    with open(p, 'wb') as h:
        np.array(chi.shape[::-1], 'i4').tofile(h)
        for q in f + [chi, s]:
            q.tofile(h)
    y = []
    for seed in range(1, seeds + 1):
        subprocess.check_call([exe, p, p + '.o', '4', str(packets), str(seed), str(threads),
                               str(EPS)])
        y.append(np.fromfile(p + '.o')[:-1].reshape(tuple(q//4 for q in chi.shape) + (6,)))
    f = G.cloudy_state(2, bl)[0]
    v = np.diff(f[2])[:, None, None]*-np.diff(np.cos(f[1]))[:, None]*np.diff(f[0]**3)
    v8 = np.diff(f8[2])[:, None, None]*-np.diff(np.cos(f8[1]))[:, None]*np.diff(f8[0]**3)
    vx = v*G.coarse(chi[..., None], v8, 4)[..., 0]
    out = {'blobs': bl, 'eps': EPS}
    for m in (1, 2):
        a = np.array([G.coarse(q[..., [0, 1, 4]], v, 2//m) for q in y])
        x = np.array([G.coarse(q[..., 5:], vx, 2//m) for q in y])
        out['light%d' % m] = np.concatenate([a, x], -1).mean(0).astype('f4')
        err = a[..., 0].std(0, ddof=1)/len(a)**0.5/a[..., 0].mean(0)
        out['err%d' % m] = err.astype('f2')
        print('cells x %d: error of E a cell %.2f %%' % (m, 100*np.sqrt((err**2).mean())))
    np.savez_compressed(G.CLOUDS, **out)
