#!/usr/bin/env python3
"""make_breakout_ref.py [folder with a500.txt a1000.txt a2000.txt of earlier runs]:
ref/flux_breakout.npz, the breakout of an own 1-D solver (breakout_ref.cpp) on 500, 1000 and
2000 shells, with the code's own equations.  x: flux_breakout's rows of the finest; numbers:
peak time, height, width, light left (a parabola through the peak); error: their change from
1000 to 2000 shells.  4 cores: 2, 6 and 27 min.
The equations hold the exact drag on light that moves through the gas (ver=12), the code's
since test moving_drag; without its 2 (v/c)^2 (ver=8) the flash is 1.2 % higher and 1.1 % more
light leaves.  Relativistic gas (ver=3) would lower both by another .6 % and .9 %."""
import os
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
N = (500, 1000, 2000)
FLAGS = '-O3 -march=native -fno-math-errno -fno-trapping-math -fopenmp'.split()


def table(n, d):
    if d is None:
        subprocess.run(['./breakout_ref', 'ver=12', 'n=%d' % n, 'out=a%d' % n], check=True)
    x = np.loadtxt('%s/a%d.txt' % (d or '.', n))
    t = np.arange(0.0, 14.0001, 0.1)
    z = [np.interp(t, x[:, 0], np.nan_to_num(x[:, c], nan=1.0)) for c in (1, 2, 3, 5, 6)]
    return np.array([t] + z + [0*t])   # flux_breakout's rows: t, light, gas, L, shock r, v


def numbers(z):
    """peak time (a parabola of 4th degree through the maximum), height, width, light left"""
    t, f = z[0], z[3]
    i = np.argmax(np.where(t > 8, f, 0))
    w = abs(t - t[i]) < 0.35
    c = np.polyfit(t[w] - t[i], f[w], 4)
    s = np.linspace(-0.3, 0.3, 6001)
    p, h = t[i] + s[np.argmax(np.polyval(c, s))], np.polyval(c, s).max()
    up, dn = (t > 7) & (t <= p), t >= p
    return np.array([p, h, np.interp(-h/2, -f[dn], t[dn]) - np.interp(h/2, f[up], t[up]),
                     np.sum(0.5*(f[1:] + f[:-1])*np.diff(t))])


d = sys.argv[1] if len(sys.argv) > 1 else None
if d is None:
    subprocess.run(['g++'] + FLAGS + ['-o', 'breakout_ref', os.path.join(HERE, 'breakout_ref.cpp')], check=True)
z = [table(n, d) for n in N]
q = np.array([numbers(a) for a in z])
r = (q[1] - q[0])/(q[2] - q[1])          # 4: second order, 2: first
gap = np.abs(q[2] - q[1])                # an upper bound of what is left at first order
np.savez(os.path.join(HERE, 'flux_breakout.npz'), x=z[2], numbers=q[2], error=gap)
for k, nm in enumerate(('peak time', 'height', 'width', 'light left')):
    print('%-10s %.6g +- %.1g  (ratio of the changes %.1f)' % (nm, q[2, k], gap[k], r[k]))
