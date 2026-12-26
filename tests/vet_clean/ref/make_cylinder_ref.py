#!/usr/bin/env python3
"""make_cylinder_ref.py [parts]: ref/idort_cylinder_cells.npz, the exact light of
idort_cylinder's own cells: E and the energy flux (Fx, Fy)/c at the centres of 400 cells
drawn outside the cylinder (4 parts of 100, more than a cell from its edge).  The body is
the cells whose centre lies in r < 1, opacity and source constant in each: it shines 1.3 %
more than the round disc, and light traced through it with every direction misses the disc's
light along y = 0 by .020.  Its periodic neighbours in y, 300 on either side: the nearest 6
as cells, those beyond as discs of the cells' area.  1440 azimuths x 12 Gauss polar angles,
steps of 1/8 cell.  About a core hour a part.  Ein: E averaged over each of the 16 cells
inside next to y = 0, x > 0 (8 x 8 points a cell, steps of 1/16 cell): the code's E is a
cell's average, 2 % below its centre's value in the last cell before the edge."""
import multiprocessing as mp
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
N, KAP, NPH, NIM, NEAR = 128, 10.0, 1440, 300, 6     # cells across, opacity, azimuths, images
DX = 8.0/N
X = -4 + (np.arange(N) + 0.5)*DX
K = np.where(np.add.outer(X**2, X**2) < 1, KAP, 0.0)
R2 = (K > 0).sum()*DX*DX/np.pi                       # the cells' area as a disc's radius^2


def light(p, nsub=8):
    """(E, Fx, Fy) at the point p, in steps of 1/nsub cell"""
    g, w = np.polynomial.legendre.leggauss(12)
    st, w = np.sqrt(1 - (0.5*(g + 1))**2), 0.5*w
    ph = (np.arange(NPH) + 0.5)*2*np.pi/NPH
    c, s = np.cos(ph), np.sin(ph)
    inten, tau, ds = np.zeros((12, NPH)), np.zeros(NPH), DX/nsub

    def add(h, dt):
        t2 = tau[h] + dt
        inten[:, h] += np.exp(-tau[h]/st[:, None]) - np.exp(-t2/st[:, None])
        tau[h] = t2
    for a in sorted(range(-NIM, NIM + 1), key=abs):
        b = -p[0]*c + (8*a - p[1])*s
        h2 = p[0]**2 + (8*a - p[1])**2 - b*b
        h = np.nonzero((h2 < 1.1**2) & (b > -1.1))[0]   # (from inside: its centre behind)
        if abs(a) > NEAR:
            h = h[h2[h] < R2]
            hh = np.sqrt(R2 - h2[h])
            out = (4 - p[0]*np.sign(c[h]))/np.abs(c[h])
            add(h, KAP*np.maximum(np.minimum(b[h] + hh, out) - (b[h] - hh), 0))
            continue
        for q in range(int(2.2/ds)):
            way = b[h] - 1.1 + (q + 0.5)*ds
            x, y = p[0] + way*c[h], p[1] + way*s[h] - 8*a
            i, j = (np.clip(((z + 4)/DX).astype(int), 0, N - 1) for z in (x, y))
            dt = np.where((way > 0) & (np.abs(x) < 4), K[j, i], 0)*ds
            if dt.any():
                add(h, dt)
    e = w[:, None]*inten
    return (e.sum(0).mean(), -(st[:, None]*e*c).sum(0).mean(),
            -(st[:, None]*e*s).sum(0).mean())


def cells(part):
    r, o = np.random.default_rng(100 + part), []
    while len(o) < 100:
        i, j = r.integers(0, N, 2)
        if np.hypot(X[i], X[j]) > 1.05 + DX:
            o.append((i, j))
    return o


def inside(s):   # (the row above y = 0: the one below is its mirror)
    return [(x + a, DX/2 + b) for x in X[(X > 0) & (X < 1)] for a in s for b in s]


if __name__ == '__main__':
    ij = [a for q in range(int(sys.argv[1]) if len(sys.argv) > 1 else 4) for a in cells(q)]
    with mp.Pool() as pool:
        f = np.array(pool.map(light, [(X[i], X[j]) for i, j in ij], chunksize=1))
        s = ((np.arange(8) + 0.5)/8 - 0.5)*DX
        e = pool.starmap(light, [(p, 16) for p in inside(s)], chunksize=1)
    np.savez(os.path.join(HERE, 'idort_cylinder_cells.npz'), i=[a[0] for a in ij],
             j=[a[1] for a in ij], E=f[:, 0], Fx=f[:, 1], Fy=f[:, 2],
             Ein=np.array(e)[:, 0].reshape(-1, len(s)**2).mean(1))
