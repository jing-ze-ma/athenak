"""Where is a star's surface, and how sharp is it on the grid?  Per dump: radius of depth
0.1, 1, 30 (mean column), the spread of depth 1 over single columns, the number of cells
between depth 0.1 and 30, the own depth of the cell that holds depth 1 (median, 90 %,
99 % of the columns), and the share of columns with a cliff: an x1 cell of own depth
> 3 whose outer neighbour has < 0.3 (and > 1 | < 0.1).
  python3 surf_pos.py --grid X1GRID --table ROSSELAND --vett tests/vet_clean DUMP [DUMP ..]
(--grid, --table, --vett as for lat_chi.py)"""
import argparse, contextlib, io, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lat_chi as L

p = argparse.ArgumentParser()
p.add_argument('--grid'); p.add_argument('--table'); p.add_argument('--vett')
p.add_argument('dumps', nargs='+')
a = p.parse_args()
for f in a.dumps:
    with contextlib.redirect_stdout(io.StringIO()):
        h, deck, tab, rf, _, tu, du, ku, gm1 = L.load(argparse.Namespace(
            dump=f, vett=a.vett, grid=a.grid, table=a.table))
    d = h['dens'].astype(float)
    c = d*ku*L.kappa(tab, gm1*h['eint']/d*tu, d*du)*np.diff(rf)
    c = c.reshape(-1, c.shape[-1])
    tc = np.concatenate([np.cumsum(c[:, ::-1], 1)[:, ::-1], 0*c[:, :1]], 1)
    tm = tc.mean(0)
    r = lambda t, z: np.interp(-z, -t, rf)
    s = slice(None, None, max(1, len(c)//4000))
    r1 = np.array([r(t, 1.0) for t in tc[s]])
    n = ((tc[:, 1:] < 30) & (tc[:, :-1] > 0.1)).sum(1)
    k1 = (tc[:, 1:] < 1).argmax(1)
    q = np.quantile(c[np.arange(len(c)), k1], (.5, .9, .99))
    cl = [((c[:, :-1] > x) & (c[:, 1:] < y)).any(1).mean() for x, y in ((3, .3), (1, .1))]
    print('t %.4e | mean column: depth .1, 1, 30 at %.3e %.3e %.3e | depth 1, columns: '
          'min %.3e median %.3e max %.3e | cells at depth .1-30: min %d median %d | '
          'own depth of the surface cell: %.3g %.3g %.3g | '
          'cliff columns %.4f (3|.3) %.4f (1|.1)' % (h['time'], r(tm, .1), r(tm, 1),
          r(tm, 30), r1.min(), np.median(r1), r1.max(), n.min(), np.median(n), *q, *cl),
          flush=True)
