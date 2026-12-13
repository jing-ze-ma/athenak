# flipcells.py TABLE VETT_DIR FIRST_DIR OUT NAME=DIR[,DIR2] ...   (lat_chi.py and rd.py of readers_1211 beside it)
# The flip cells of rule (b) (same windows and |s| as coolcount.py: s = mean over 8 cycles of (-1)^n dlnE_n less its shell
# median, |s| > .05), cell by cell: is the window a period-2 swing or one large step?  Reads vet_e of every cycle, and hydro_w
# + vet where a run has them.  One text table per run, one npz with E(cycle) round all flip cells.  No run needed.
# d_n = dlnE_n less its shell median.  r1 = sum d_n d_n+1 / sum d_n^2 in the window: -.875 for a pure period 2 of 8 steps,
# 0 for one single step, > 0 for a smooth drift.  nalt: sign changes of d (7 = every cycle).  s1: s without its largest step.
import argparse, contextlib, io, os, sys
import numpy as np
table, vdir, first, out, runs = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5:]
sys.path[:0] = [vdir, os.path.dirname(os.path.abspath(__file__))]
import vett, lat_chi as L, rd
fh, fv = rd.dumps([first], 'hydro_w'), rd.dumps([first], 'vet')
c0 = max(set(fh) & set(fv))
read = lambda f: rd.one_cell(vett.read_bin(f))['vet_e'].astype(float)


def state(f, g):   # half-cell depths along r, theta, phi; rho, T, velocities over dx/dt = 1, E, F/cE
    with contextlib.redirect_stdout(io.StringIO()):
        h, deck, tab, rf, _, tu, du, ku, gm1 = L.load(argparse.Namespace(dump=f, vett=vdir, grid=None, table=table))
    me, z = deck['mesh'], rd.one_cell(vett.read_bin(g))
    rho = h['dens'].astype(float)
    T = gm1*h['eint']/rho*tu
    chi = rho*ku*L.kappa(tab, T, rho*du)
    nk, nj = rho.shape[:2]
    x2, x3 = [(float(me['x%dmin' % d]), float(me['x%dmax' % d])) for d in (2, 3)]
    r = .5*(rf[1:] + rf[:-1])
    w = np.array([np.broadcast_to(a, rho.shape) for a in (
        np.diff(rf), r*(x2[1] - x2[0])/nj,
        (np.sin(x2[0] + (np.arange(nj) + .5)*(x2[1] - x2[0])/nj)[:, None]*r)*(x3[1] - x3[0])/nk)])
    return dict(tr=.5*chi*w[0], tt=.5*chi*w[1], tp=.5*chi*w[2], rho=rho, T=T, vr=h['velx']/w[0], vt=h['vely']/w[1],
                vp=h['velz']/w[2], E=z['vet_e'], Fr=z['vet_f1'], Ft=z['vet_f2'], Fp=z['vet_f3'])


R, flips, time = {}, {}, {}
for a in runs:
    name, ds = a.split('=')
    ds = ds.split(',')
    fe = {n - c0: f for n, f in {**rd.dumps(ds, 'vet'), **rd.dumps(ds, 'vet_e')}.items()}
    end = max(fe)
    off = end % 8
    if [n for n in range(1, end + 1) if n not in fe]:
        sys.exit(name + ': a cycle without E')
    R[name] = (ds, fe, end, off)
    e0, D, flips[name] = read(fv[c0]), [], []
    for n in range(1, end + 1):
        e = read(fe[n])
        d = np.log(e/e0)
        e0 = e
        if n <= off:
            continue
        D.append(d - np.median(d.reshape(-1, d.shape[-1]), 0))
        if len(D) < 8:
            continue
        sg = np.array([(-1)**q for q in range(n - 7, n + 1)])
        s = sum(g*x for g, x in zip(sg, D))/8   # (coolcount takes the median of s: the two differ by < 1e-3 where d is small)
        s -= np.median(s.reshape(-1, s.shape[-1]), 0)
        for p in map(tuple, np.argwhere(np.abs(s) > .05)):
            x = np.array([y[p] for y in D])
            b = np.abs(x).argmax()
            flips[name].append((*p, n - 7, s[p], x[b], n - 7 + b, (s[p]*8 - sg[b]*x[b])/8, (x[1:]*x[:-1]).sum()/(x*x).sum(),
                                (x[1:]*x[:-1] < 0).sum(), *x))
        D = []
    F = flips[name]
    dp = [f for f in F if f[2] < 160]
    print('== %s cycles 1-%d: %d flips (< 160: %d, >= 160: %d). Of the < 160: r1 < -.5: %d, -.5..-.2: %d, > -.2: %d; nalt >= 6: '
          '%d; |s1| > .05 without the largest step: %d' % (name, end, len(F), len(dp), len(F) - len(dp), *(
              sum(lo <= f[8] < hi for f in dp) for lo, hi in ((-9, -.5), (-.5, -.2), (-.2, 9))), sum(f[9] >= 6 for f in dp),
              sum(abs(f[7]) > .05 for f in dp)))
    np.savetxt('%s_%s.txt' % (out, name), F or np.zeros((0, 18)), '%d %d %d %d %.3f %.3f %d %.3f %.2f %d' + ' %.3f'*8,
               header='k j i first_cycle s largest_d at_cycle s1 r1 nalt d_1..d_8')
    sys.stdout.flush()
cells = sorted({f[:3] for F in flips.values() for f in F})
print('distinct cells, all runs: %d; in n runs: %s' % (len(cells), np.bincount(
    [sum(c in {f[:3] for f in F} for F in flips.values()) for c in cells])[1:]))
C = np.array(cells).reshape(-1, 3)
o = {'cells': C, 'c0': c0}   # (cubes: cell, 3 in phi, 3 in theta, 5 in r)
K, J, I = [C[:, q, None] + np.arange(-h, h + 1) for q, h in ((0, 1), (1, 1), (2, 2))]


def cut(x):
    return x[(K % x.shape[0])[:, :, None, None], (J % x.shape[1])[:, None, :, None],
             np.clip(I, 0, x.shape[2] - 1)[:, None, None, :]].astype(np.float32)


S = state(fh[c0], fv[c0])
o.update({'s_start_' + q: cut(v) for q, v in S.items()})
for name, (ds, fe, end, off) in R.items():
    o['E_' + name] = np.array([cut(read(fe[n]) if n else read(fv[c0])) for n in range(end + 1)])
    h, g = [{n - c0: f for n, f in rd.dumps(ds, v).items()} for v in ('hydro_w', 'vet')]
    for n in sorted(set(h) & set(g)):
        if n:
            o.update({'s_%s_%d_%s' % (name, n, q): cut(v) for q, v in state(h[n], g[n]).items()})
np.savez_compressed(out + '.npz', **o)
print('%s.npz %.1f MB, states: %s' % (out, os.path.getsize(out + '.npz')/1e6, sorted({q.rsplit('_', 1)[0] for q in o if q[:2] == 's_'})))
