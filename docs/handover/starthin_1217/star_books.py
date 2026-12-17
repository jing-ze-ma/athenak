"""star_books.py: does the rays' own light balance in each thin cell of a rad_vet star?  From restart files alone (reads only, no run, no GPU).

usage:  python3 star_books.py [--proc N] [--every K] [--depth T] [--in C] --grid ANY_DUMP.bin FILE1.rst [FILE2.rst ...]
  --grid   any .bin dump of the same run: only its grid is read
  --proc   processes, one MeshBlock each (default 4)          --every  every K-th MeshBlock only (default 1)
  --depth  cells thinner than T optical depths along r (default 1e-3, kappa = 0.34 cm^2/g: the source term, left out here, is at most T)
  --in     "away from the walls" = C or more columns from the mesh's own x2 and x3 walls (default 8)
needs python3, numpy and star_thin.py, athpack.py, bin_convert.py in the same directory.  Spherical-polar stars, restart layout 11, rays on.

R = [J - J(step before)]/(c dt) + (1/V) sum of +-A F, F the rays' stored face fluxes; printed as R dr/J.  R > 0: more light leaves the cell than enters it.
Cells with w = 1 only (max(|H|/J, C1/1.5) >= 0.6).  J/shell = J over the median J of the same shell in the same MeshBlock; "edge": J changes by more than 30 % to one of its four lateral neighbours (a shadow's edge)."""
import os, sys, types, multiprocessing
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.modules.setdefault('h5py', types.ModuleType('h5py'))
import star_thin as T, bin_convert
C, KAP = 2.99792458e10, 0.34; OPT = {'--proc': '4', '--every': '1', '--depth': '1e-3', '--in': '8', '--grid': None}
def block(job):
    name, m, xf, mt, mp, lim = job; s = T.setup(name); g = s.g; A = (slice(g, -g),)*3; f = lambda n, q=m, o=s.nq: s.ch(q, s.q0+o+n)[A]; x1, x2, x3 = xf
    J, Jn = f(22), f(22, m, 0); bad = ~(J > 0); J = np.where(bad, np.nan, J); E = s.ch(m, s.m0-1)[A]; rho = np.frombuffer(s.r.get(m*s.size, s.cell), '<f8').reshape(s.n)[A]; F1, F2, F3 = f(31), f(23), f(35); t = s.ch(0, s.m0-2)[0, 0, :2]
    U2 = np.concatenate([F2[:, 1:], f(23, mt)[:, :1]], 1); U3 = np.concatenate([F3[1:], f(35, mp)[:1]], 0); U1 = np.concatenate([F1[..., 1:], np.full(F1.shape[:2]+(1,), np.nan)], 2)
    dm = np.cos(x2[:-1])-np.cos(x2[1:]); dp = np.diff(x3)[:, None, None]; dr = np.diff(x1); V = np.diff(x1**3)/3*dm[:, None]*dp; h = .5*np.diff(x1**2)
    R = ((x1[1:]**2*U1-x1[:-1]**2*F1)*dm[:, None]*dp+h*(np.sin(x2[1:])[:, None]*U2-np.sin(x2[:-1])[:, None]*F2)*dp+h*np.diff(x2)[:, None]*(U3-F3))/V+(J-Jn)/(C*(t[1]-t[0]))
    H = np.sqrt(sum((f(6+a)+f(9+a))**2 for a in range(3)))/J; tau = KAP*rho*dr; r = .5*(x1[1:]+x1[:-1])*np.ones(J.shape); n3, n2, n1 = J.shape; far = lambda n, a, b, l0, l1: np.minimum(np.where(abs(a-l0) < 1e-9, np.arange(n), 9999), np.where(abs(b-l1) < 1e-9, n-1-np.arange(n), 9999))
    c2, c3 = far(n2, x2[0], x2[-1], lim[0], lim[1])[None, :, None]*np.ones(J.shape, int), far(n3, x3[0], x3[-1], lim[2], lim[3])[:, None, None]*np.ones(J.shape, int); ed = np.zeros(J.shape, bool)
    for ax in (0, 1):
        a = np.take(J, range(1, J.shape[ax]), ax); b = np.take(J, range(J.shape[ax]-1), ax); q = np.maximum(a, b) > 1.3*np.minimum(a, b); z = np.zeros_like(np.take(ed, [0], ax)); ed |= np.concatenate([q, z], ax) | np.concatenate([z, q], ax)
    k = np.isfinite(R) & (tau < float(OPT['--depth'])) & (np.maximum(H, f(21)/J/1.5) >= .6); js = J/np.nanmedian(J, (0, 1)); return np.stack([v[k] for v in (R*dr/J, E/J-1, r, np.minimum(c2, 9999), np.minimum(c3, 9999), js, ed, E/np.median(E, (0, 1)))]).astype('f4'), k.size, int(bad.sum())
def line(lab, R, e):
    if R.size < 20: print('    %-34s %9d cells' % (lab, R.size)); return
    q = np.abs(R); c = np.corrcoef(R.astype('f8'), np.clip(e, -1, 20).astype('f8'))[0, 1]; print('    %-34s %9d | %.1e %.1e %.1e | %+.1e | %+.2f | %+.3f %.3f, %.2f %.2f %.2f' % (lab, R.size, np.median(q), np.percentile(q, 90), np.percentile(q, 99), R.mean(), c, e.mean(), e.std(), np.percentile(1+e, 1), np.percentile(1+e, 99), 1+e.max()))
def main():
    v = sys.argv[1:]
    while v and v[0] in OPT: OPT[v[0]] = v[1]; v = v[2:]
    if not v or not OPT['--grid']: raise SystemExit(__doc__)
    B = bin_convert.read_binary(OPT['--grid']); near = int(OPT['--in'])
    for name in v:
        s = T.setup(name); P = s.par
        if s.cub: raise SystemExit('cubed sphere: not for this script')
        sh = [int(P['meshblock/nx%d' % q]) for q in (1, 2, 3)]; lim = [float(P['mesh/x%d%s' % (q, e)]) for q in (2, 3) for e in ('min', 'max')]; xf = [[np.array(B['mb_x%df' % q][m], 'f8') if 'mb_x%df' % q in B else np.linspace(B['mb_geometry'][m][2*q-2], B['mb_geometry'][m][2*q-1], sh[q-1]+1) for q in (1, 2, 3)] for m in range(s.nmb)]
        key = lambda x, a, b: (round(x[0][0]/x[0][-1], 8), '%.8e' % x[0][-1], round(a, 8), round(b, 8)); at = {key(x, x[1][0], x[2][0]): m for m, x in enumerate(xf)}; jobs = []; lost = 0
        for m in range(0, s.nmb, int(OPT['--every'])):
            x = xf[m]; a = lim[0] if abs(x[1][-1]-lim[1]) < 1e-9 else x[1][-1]; b = lim[2] if abs(x[2][-1]-lim[3]) < 1e-9 else x[2][-1]; mt, mp = at.get(key(x, a, x[2][0])), at.get(key(x, x[1][0], b))
            if mt is None or mp is None: lost += 1
            else: jobs.append((name, m, x, mt, mp, lim))
        with multiprocessing.get_context('fork').Pool(int(OPT['--proc'])) as p: Q = p.map(block, jobs, chunksize=1)
        D = np.concatenate([q[0] for q in Q], 1); R, e, r, c2, c3, js, ed, es = D; print('\n=== %s: time %.6g s, %d of %d MeshBlocks%s; %d of %d cells are thin with w = 1; %d cells without ray light' % (name, s.time, len(jobs), s.nmb, ' (%d left out: no lateral neighbour of the same size)' % lost if lost else '', R.size, sum(q[1] for q in Q), sum(q[2] for q in Q)))
        if R.size < 100: continue
        print('    cells | |R| dr/J median 90% 99% | mean of R dr/J | correlation of R with E/J - 1 | E/J - 1 mean, rms, E/J 1% 99% max'); g = np.exp(np.linspace(np.log(r.min()*.99999), np.log(r.max()*1.00001), 5)); i = (c2 >= near) & (c3 >= near)
        for a, b in zip(g[:-1], g[1:]):
            k = (r >= a) & (r < b); print('  r %.3g-%.3g cm' % (a, b)); line('%d or more columns from the walls' % near, R[k & i], e[k & i]); line('  of these: no shadow edge', R[k & i & (ed == 0)], e[k & i & (ed == 0)]); line('  of these: at a shadow edge', R[k & i & (ed > 0)], e[k & i & (ed > 0)])
            for lo, hi, lab in ((0, .1, 'J/shell < 0.1'), (.1, .5, '0.1 - 0.5'), (.5, 2, '0.5 - 2'), (2, 1e9, '> 2')): q = k & i & (js >= lo) & (js < hi); line('  of these: '+lab, R[q], e[q])
            line('x2 wall, column 0', R[k & (c2 == 0) & (c3 >= near)], e[k & (c2 == 0) & (c3 >= near)]); line('x3 wall, column 0', R[k & (c3 == 0) & (c2 >= near)], e[k & (c3 == 0) & (c2 >= near)]); line('corner columns', R[k & (c3 == 0) & (c2 == 0)], e[k & (c3 == 0) & (c2 == 0)])
        sys.stdout.flush()
if __name__ == '__main__': main()
