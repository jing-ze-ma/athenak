# coolcount.py TABLE VETT_DIR FIRST_DIR NAME=DIR[,DIR2] ...  (lat_chi.py and rd.py beside it; the first run is the
# reference): false cooling, flips, thin gas and wall rows of runs from one restart with vet_e every cycle.
# FIRST_DIR: the run that wrote the restart; its last hydro_w + vet are cycle 0.  C0=N (environment) names cycle 0 instead
# (a fresh run: C0=0 and FIRST_DIR = the run itself).  Stops on a layered mesh (rd.one_cell), a missing or doubled cycle.  Opaque cells: chi dr >= 10 at cycle 0,
# one fixed list for all runs, so that a cell that cools can't leave it.  False cooling: E below all six neighbours.
import argparse, contextlib, glob, io, os, re, sys
import numpy as np
table, vdir, first, runs = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]
sys.path[:0] = [vdir, os.path.dirname(os.path.abspath(__file__))]
import vett, lat_chi as L, rd


def cyc(f):
    return int(re.search(rb'cycle=\s*(\d+)', open(f, 'rb').read(4096))[1])


def dumps(ds, v):
    return rd.dumps(ds, v)


def depths(f):   # cell depth chi dr, tau, the shell radii
    with contextlib.redirect_stdout(io.StringIO()):
        h, deck, tab, rf, _, tu, du, ku, gm1 = L.load(argparse.Namespace(dump=f, vett=vdir, grid=None, table=table))
    rho = h['dens'].astype(float)
    t = rho*ku*L.kappa(tab, gm1*h['eint']/rho*tu, rho*du)*np.diff(rf)
    return t, np.cumsum(t[..., ::-1], -1)[..., ::-1]


def lowest(e):   # smallest of the six neighbours over E (theta and phi periodic), shells 1 ... n-2
    q = np.minimum(e[..., :-2], e[..., 2:])
    for ax in (0, 1):
        for k in (1, -1):
            q = np.minimum(q, np.roll(e, k, ax)[..., 1:-1])
    return np.pad(q/e[..., 1:-1], ((0, 0), (0, 0), (1, 1)))


def seam(e, e0):   # the largest step in c129's patch at the theta seam (k 14-29, j 248-3, shells 408-429)
    if e.shape[1] != 256 or e.shape[2] < 430:
        return float('nan')
    q = np.ix_(np.arange(14, 30), np.arange(248, 260) % 256, np.arange(408, 430))
    return np.abs(np.log(e[q]/e0[q])).max()


fh, fv = dumps([first], 'hydro_w'), dumps([first], 'vet')
c0 = int(os.environ['C0']) if 'C0' in os.environ else max(set(fh) & set(fv))
dep, tau = depths(fh[c0])
E0 = rd.one_cell(vett.read_bin(fv[c0]))['vet_e'].astype(float)
op, thin = dep >= 10, dep < 0.3
print('cycle 0 = %d; opaque cells %d, cells < .3 deep %d' % (c0, op.sum(), thin.sum()))
tm = np.median(tau, (0, 1))
P = tuple(int(v) for v in os.environ.get('CELL', '175,32,149').split(','))   # the named cell, k j i
ref = {}
for a in runs:
    name, ds = a.split('=')
    ds = ds.split(',')
    fe = {n - c0: f for n, f in {**dumps(ds, 'vet'), **dumps(ds, 'vet_e')}.items()}
    end = max(fe)
    off = end % 8
    fw = {n - c0: f for n, f in dumps(ds, 'hydro_w').items()}
    miss = [n for n in range(1, end + 1) if n not in fe]
    if miss:
        sys.exit('%s: no E at cycles %s after %d' % (name, miss, c0))
    print('== %s, cycles 1-%d' % (name, end))
    s, step, e0, ever, named = {}, {}, E0, np.zeros(E0.shape, bool), []
    for n in range(0, end + 1):
        e = rd.one_cell(vett.read_bin(fe[n]))['vet_e'].astype(float) if n else E0
        q = lowest(e)*op
        named.append('%.3g%s' % (e[P], '*' if q[P] > 1 else ''))
        if n:
            ever |= q > 1
            w = (n - 1 - off)//8   # (windows of 8 cycles that end with the run; -1: the first end % 8 cycles)
            h = np.abs(np.log(e/e0)).max((0, 1))   # (the largest step of any period)
            step[w] = np.maximum(step.get(w, (0.0, 0.0, 0.0)), (h[:160].max(), h[160:].max(), seam(e, e0)))
            s[w] = s.get(w, 0.0) + (-1)**n*np.log(e/e0)/8
        if n in fw and n:   # (opaque at this cycle: where the run has hydro_w)
            o = lowest(e)*(depths(fw[n])[0] >= 10)
            print('   cycle %2d: cells opaque AT THIS CYCLE below all six: %d; by > 5 %%: %d; by > 2x: %d' % (
                  n, (o > 1).sum(), (o > 1.05).sum(), (o > 2).sum()))
        if n in (0, 1, 24, 40, 120, end):
            print('   cycle %2d: opaque cells below all six neighbours: %d; by > 5 %%: %d; by > 2x: %d' % (
                  n, (q > 1).sum(), (q > 1.05).sum(), (q > 2).sum()))
            np.savetxt('cool_%s_%d.txt' % (name, n), [(*p, dep[tuple(p)], E0[tuple(p)], e[tuple(p)], q[tuple(p)])
                       for p in np.argwhere(q > 1)] or np.zeros((0, 7)), '%d %d %d %.3g %.4e %.4e %.3f',
                       header='k j i  chi dr, E at cycle 0  E now  smallest neighbour/E')
        if n in (24, 40):   # E of the wall rows against the middle; shell means
            z = e.mean(0)
            mid = z[8:-8].mean(0)
            g = (tm > 0.01) & (tm < 10)
            x = [np.sqrt(((z[j]/mid - 1)[g]**2).mean()) for j in (0, -1)]
            print('   cycle %2d: E of the first | last theta row over the middle - 1, rms over tau .01-10: %.4f | %.4f' % (
                  n, *x))
            if n in ref:
                y = np.abs(e.mean((0, 1))/ref[n].mean((0, 1)) - 1)
                r = np.log(e/ref[n])
                print('             against the first run: shell mean E at most %.1e (shell %d); |ln E| median | largest, cells '
                      '< .3 deep %.1e | %.2g, .3-10 %.1e | %.2g, > 10 %.1e | %.2g' % (y.max(), y.argmax(), *(
                          f(abs(r[g])) for g in (thin, ~thin & ~op, op) for f in (np.median, np.max))))
            elif a == runs[0]:
                ref[n] = e
        e0 = e
    print('   opaque cells ever below all six, cycles 1-%d: %d' % (end, ever.sum()))
    print('   E of cell (k, j, i) = %s, cycles 0-%d, * = below all six: %s' % (P, end, ' '.join(named)))
    for w in sorted(s):
        if w < 0:
            print('   cycles 1-%d: largest step: shell < 160: %.3f, >= 160: %.3f; SEAM PATCH %.4f' % (off, *step[w]))
            continue
        x = np.abs(s[w] - np.median(s[w].reshape(-1, s[w].shape[-1]), 0))
        m = x > 0.05
        i = np.nonzero(m.any((0, 1)))[0]
        print('   flips, cycles %2d-%2d: |s| > .05: %d (shell < 160: %d, >= 160: %d; < .3 deep: %d), largest %.3f at %s, deepest-'
              'set shell %s' % (off + 8*w + 1, off + 8*w + 8, m.sum(), m[..., :160].sum(), m[..., 160:].sum(), (m & thin).sum(), x.max(),
                                tuple(int(v) for v in np.unravel_index(x.argmax(), x.shape)), i[0] if len(i) else '-'))
        print('          largest step |ln E_n/E_n-1|: shell < 160: %.3f, >= 160: %.3f; SEAM PATCH %.4f' % tuple(step[w]))
    sys.stdout.flush()
