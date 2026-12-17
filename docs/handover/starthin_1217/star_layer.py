"""star_layer.py: where does E leave the rays' J?  The layer from tau = 10 outward of a rad_vet star, shell by shell, from restart files alone (reads only, no run, no GPU).

usage:  python3 star_layer.py [--proc N] [--in C] [--tau T] [--rows N] [--chi FILE.npy] --grid ANY_DUMP.bin FILE1.rst [FILE2.rst ...]
  --grid any .bin dump of the same run (only its grid is read)   --proc processes, one MeshBlock each (default 4; a process needs about 800 bytes per cell of a block: t9 of 8 blocks 7 GB)   --in C: only cells C or more columns from the mesh's own x2, x3 walls (default 8)
  --tau  start at this optical depth of the mean star (default 10)   --rows printed rows (default 24): each is a group of neighbouring shells, equally many per unit of ln(tau) as far as the grid allows
  --chi  the extinction in 1/cm of every cell, numpy array (MeshBlock, x3, x2, x1) without ghosts (default: 0.34 rho)
needs python3, numpy and star_thin.py, athpack.py, bin_convert.py in the same directory.  Spherical-polar stars, restart layout 11, rays on.  No cut in tau per cell or w.  First, per column, how many cells the photosphere has.

tau = integral of 0.34 rho dr of the shell means, from the top (kappa of electrons: the table's iron bump is not in it).  w of a face rebuilt as the code's: g = max(|H - (beta + D beta) J|/J, exp(-tau_cell) C1/1.5) of the larger side.
  T   the solve's thick (telegraph) law for the face flux as stored, with the solve's E        K = g+ E_L + g- E_R: the solve's thin law (equal to the rays' flux where E = J)
  solve = (1 - w) T + w K: the flux that moves E (rebuilt, no limiter)      rays = the rays' flux as the solve takes it (by optical depth between the two cells, RayFaceDepth).      All are sums over the shell's faces, divided by "solve" at the first row: 1.000 = the light that comes from below
R = [J - J(step before)]/(c dt) + div F_rays, in J per cell (times dr/J).  In a perfect sweep R = tau_cell (S/J - 1); "source" is this with S = E (scattering).  R - source = what the sweep creates (+) or loses (-); both as sums over the shells of the row (a MeshBlock's outermost cells left out)
halves: the cells of each shell of a MeshBlock with the smaller (smooth) and larger (clumpy) contrast of rho to the four lateral neighbours"""
import os, sys, types, multiprocessing
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.modules.setdefault('h5py', types.ModuleType('h5py'))
import star_thin as T, bin_convert
C, KAP = 2.99792458e10, 0.34; OPT = {'--proc': '4', '--in': '8', '--grid': None, '--tau': '10', '--rows': '24', '--chi': None}
COL = ('n', 'w0', 'wm', 'w1', 'E', 'J', 'q', 'R', 'S', 'nR', 'a', 'T', 'K', 'sol', 'ray', 'rho', 'nq')
def block(job):
    name, m, xf, lim = job; s = T.setup(name); g = s.g; A = (slice(g, -g),)*3; f = lambda n, q=m, o=s.nq: s.ch(q, s.q0+o+n)[A]; raw = lambda n: np.frombuffer(s.r.get(m*s.size+n*s.cell, s.cell), '<f8').reshape(s.n)[A]; x1, x2, x3 = xf; near = int(OPT['--in'])
    J, Jn = f(22), f(22, m, 0); J = np.where(J > 0, J, np.nan); E = s.ch(m, s.m0-1)[A]; rho = raw(0); chi = np.load(OPT['--chi'], mmap_mode='r')[m] if OPT['--chi'] else KAP*rho; be = [raw(1+a)/rho/C for a in range(3)]; F1, F2, F3 = f(31), f(23), f(35); t = s.ch(0, s.m0-2)[0, 0, :2]
    dm = np.cos(x2[:-1])-np.cos(x2[1:]); dp = np.diff(x3)[:, None, None]; dr = np.diff(x1); V = np.diff(x1**3)/3*dm[:, None]*dp; h = .5*np.diff(x1**2); om = dm[:, None]*dp*np.ones(J.shape)
    D = [f(q)/J for q in range(6)]; ix = ((0, 3, 4), (3, 1, 5), (4, 5, 2)); H = np.sqrt(sum(((f(6+a)+f(9+a))/J-be[a]-sum(D[ix[a][b]]*be[b] for b in range(3)))**2 for a in range(3))); tau = chi*dr; G = np.maximum(H, np.exp(-tau)*f(21)/J/1.5)
    z = np.clip((np.maximum(G[..., 1:], G[..., :-1])-.3)/.3, 0, 1); w = np.full(J.shape, np.nan); w[..., 1:] = z*z*(3-2*z); wc = w.copy(); wc[..., :-1] = .5*(w[..., :-1]+w[..., 1:])
    Tf, q = s.ch(m, s.m0)[A]/C, E/J; P, M = [f(6+a) for a in range(3)], [f(9+a) for a in range(3)]; r = .5*(x1[1:]+x1[:-1]); sn = np.sin(.5*(x2[1:]+x2[:-1]))[:, None]; hd = [None, .5*chi*r*np.diff(x2)[:, None], .5*chi*r*sn*np.diff(x3)[:, None, None]]
    both = s.par.get('rad_vet/face_donor_both', 'false') == 'true'
    def depth(a, fr):
        # RayFaceDepth at the low faces: the rays' flux between the two cell centres; NaN at the block's first face
        ax = 2-a; n = J.shape[ax]; lo = lambda v: np.take(v, range(n-1), ax); hi = lambda v: np.take(v, range(1, n), ax); fr = hi(fr)
        if a == 0: tl, tr, gl, gr = lo(chi*(x1[1:]-r)), hi(chi*(r-x1[:-1])), (r[:-1]/x1[1:-1])**2, (r[1:]/x1[1:-1])**2
        else: tl, tr, gl, gr = lo(hd[a]), hi(hd[a]), 1., 1.
        hl, hr, pl, mr = lo(P[a]+M[a]), hi(P[a]+M[a]), lo(P[a]), hi(M[a]); wl, wr = gl*tr/(tl+tr), gr*tl/(tl+tr); mx = np.maximum(abs(gl*hl), abs(gr*hr)); ej = np.where(mx > 0, np.minimum(abs(gl*hl-gr*hr)/np.where(mx > 0, mx, 1), 1), 1)
        u = fr > 0; den = gl*pl-gr*mr; qq = np.where(den > 0, gl*pl/np.where(den > 0, den, 1), 1.*u); ga = (np.where(u, gl, gr)-1)*fr; qq = qq if both else 1.*u; e = ej*(qq*np.exp(-tl)+(1-qq)*np.exp(-tr)); fy = (1-e)*(wl*hl+wr*hr)+e*(fr+ga); b = qq*np.expm1(-tl)**2*np.exp(-tr)+(1-qq)*np.expm1(-tr)**2*np.exp(-tl); fy = fy+b*(.5*(gl+gr)*(pl+mr)-fy)
        sm = np.maximum(pl-mr, 1e-300); dd = fy-pl-mr; pp, mm = np.maximum(pl+dd*pl/sm, 0), np.minimum(mr-dd*mr/sm, 0); z = np.full_like(np.take(J, [0], ax), np.nan); return np.concatenate([z, fy], ax), np.concatenate([z, pp*lo(q)+mm*hi(q)], ax)
    F1, Kf = depth(0, F1); F2, F3 = depth(1, F2)[0], depth(2, F3)[0]; up = lambda v, ax: np.concatenate([np.take(v, range(1, v.shape[ax]), ax), np.full_like(np.take(v, [0], ax), np.nan)], ax); sol = np.where(w >= 1, Kf, np.where(w <= 0, Tf, (1-w)*Tf+w*Kf))
    R = (((x1[1:]**2*up(F1, 2)-x1[:-1]**2*F1)*dm[:, None]*dp+h*(np.sin(x2[1:])[:, None]*up(F2, 1)-np.sin(x2[:-1])[:, None]*F2)*dp+h*np.diff(x2)[:, None]*(up(F3, 0)-F3))/V+(J-Jn)/(C*(t[1]-t[0])))*dr/J
    n3, n2, n1 = J.shape; far = lambda n, a, b, l0, l1: np.minimum(np.where(abs(a-l0) < 1e-9, np.arange(n), 9999), np.where(abs(b-l1) < 1e-9, n-1-np.arange(n), 9999)); inn = (far(n2, x2[0], x2[-1], lim[0], lim[1]) >= near)[None, :, None] & (far(n3, x3[0], x3[-1], lim[2], lim[3]) >= near)[:, None, None] & np.ones(J.shape, bool)
    c = np.zeros(J.shape)
    for ax in (0, 1):
        l = np.abs(np.diff(np.log(rho), axis=ax)); o = np.zeros_like(np.take(c, [0], ax)); c = np.maximum(c, np.maximum(np.concatenate([l, o], ax), np.concatenate([o, l], ax)))
    md = np.median(c, (0, 1)); out = np.zeros((3, len(COL), n1)); fr = x1[:-1]**2*om; ok0 = np.isfinite(q) & inn; okf = np.isfinite(sol) & inn; okr = np.isfinite(R) & inn
    for p, k in enumerate((np.ones(J.shape, bool), c <= md, c > md)):
        S = lambda v, kk: np.where(kk & k, v, 0.).sum((0, 1)); a, b, d = ok0*1., okf, okr
        out[p] = [S(a*om, ok0), S((wc <= .01)*om, ok0), S(((wc > .01) & (wc < .99))*om, ok0), S((wc >= .99)*om, ok0), S(E*om, ok0), S(J*om, ok0), S((q-1)*om, ok0), S(R*om, d), S(tau*(q-1)*om, d), S(om, d), S(fr, b), S(fr*Tf, b), S(fr*Kf, b), S(fr*sol, b), S(fr*F1, b), S(chi*om, inn), S(om, inn)]
    return x1, out, np.percentile(c, [50, 90], axis=(0, 1)), tau.astype('f4'), x2, x3
BAND = ((10, 3), (3, 1), (1, .3), (.3, .03))
def columns(Q):
    # per radial column of the mesh, from the top down: cells whose centre's depth from outside lies in BAND, the radius of tau = 1, the depth of the cell that holds it
    lay = {}; mid = lambda x: .5*(x[1:]+x[:-1]); near = lambda a, b: np.abs(b[None, :]-a[:, None]).argmin(1); up = None
    for x1, _, _, d, x2, x3 in Q: lay.setdefault('%.8e' % x1[0], []).append((x1, d, x2, x3))
    for k in sorted(lay, key=float, reverse=True):
        x1 = lay[k][0][0]; c2 = np.unique(np.round(np.concatenate([mid(b[2]) for b in lay[k]]), 9)); c3 = np.unique(np.round(np.concatenate([mid(b[3]) for b in lay[k]]), 9)); d = np.full((len(c3), len(c2), len(x1)-1), np.nan, 'f4')
        for b in lay[k]: j0, k0 = np.abs(c2-mid(b[2])[0]).argmin(), np.abs(c3-mid(b[3])[0]).argmin(); d[k0:k0+b[1].shape[0], j0:j0+b[1].shape[1]] = b[1]
        if up is None: t0 = np.zeros(d.shape[:2]); N = np.zeros((len(BAND),)+d.shape[:2]); r1 = np.full(d.shape[:2], np.nan); d1 = r1.copy()
        else: ix = np.ix_(near(c3, up[1]), near(c2, up[0])); t0, r1, d1 = t0[ix], r1[ix], d1[ix]; N = np.stack([q[ix] for q in N])
        out = t0[..., None]+np.cumsum(d[..., ::-1], 2, dtype='f8')[..., ::-1]; c = out-.5*d
        for n, (a, b) in enumerate(BAND): N[n] += ((c < a) & (c >= b)).sum(2)
        hit = (out >= 1) & (out-d < 1); i = hit.argmax(2); h = hit.any(2); g = lambda q: np.take_along_axis(q, i[..., None], 2)[..., 0]; dd = g(d); rr = x1[1:][i]-(1-(g(out)-dd))/dd*np.diff(x1)[i]; r1 = np.where(h, rr, r1); d1 = np.where(h, dd, d1); t0 = out[..., 0]; up = (c2, c3)
    P = lambda q: '%4.0f %4.0f %4.0f' % tuple(np.nanpercentile(q, [50, 10, 90])); ok = np.isfinite(t0); print('  %d columns: radial cells by the depth of their centre from outside (median, 10 %%, 90 %% of the columns), %% of columns with none, with one' % ok.sum())
    for n, (a, b) in enumerate(BAND): q = N[n][ok]; print('    tau %5.2f - %5.2f: %s | %5.1f %5.1f' % (a, b, P(q), 100*(q == 0).mean(), 100*(q == 1).mean()))
    u = np.nanpercentile(r1, [50, 10, 90]); v = np.nanpercentile(d1, [50, 10, 90]); print('    tau = 1 at r = %.4e cm (median), %.4e - %.4e (10 - 90 %%): a range of %.1f %% of r; depth of the cell that holds it %.2f, %.2f - %.2f' % (tuple(u)+(100*(u[2]-u[1])/u[0],)+tuple(v)))
def main():
    v = sys.argv[1:]
    while v and v[0] in OPT: OPT[v[0]] = v[1]; v = v[2:]
    if not v or not OPT['--grid']: raise SystemExit(__doc__)
    B = bin_convert.read_binary(OPT['--grid'])
    for name in v:
        s = T.setup(name); P = s.par
        if s.cub: raise SystemExit('cubed sphere: not for this script')
        sh = [int(P['meshblock/nx%d' % q]) for q in (1, 2, 3)]; lim = [float(P['mesh/x%d%s' % (q, e)]) for q in (2, 3) for e in ('min', 'max')]; xf = [[np.array(B['mb_x%df' % q][m], 'f8') if 'mb_x%df' % q in B else np.linspace(B['mb_geometry'][m][2*q-2], B['mb_geometry'][m][2*q-1], sh[q-1]+1) for q in (1, 2, 3)] for m in range(s.nmb)]
        jobs = [(name, m, x, lim) for m, x in enumerate(xf)]
        with multiprocessing.get_context('fork').Pool(int(OPT['--proc'])) as p: Q = p.map(block, jobs, chunksize=1)
        L = {}
        for x1, o, c in (q[:3] for q in Q):
            e = L.setdefault('%.8e' % x1[0], [x1, 0., 0., 0]); e[1] = e[1]+o; e[2] = e[2]+c; e[3] += 1
        L = [L[k] for k in sorted(L, key=float)]; r = np.concatenate([.5*(e[0][1:]+e[0][:-1]) for e in L]); dr = np.concatenate([np.diff(e[0]) for e in L]); U = np.concatenate([e[1] for e in L], 2); ct = np.concatenate([e[2]/e[3] for e in L], 1); u = {k: U[:, i] for i, k in enumerate(COL)}
        tau = np.cumsum((u['rho'][0]/u['nq'][0]*dr)[::-1])[::-1]; have = u['n'][0] > .5*u['nq'][0]; i0 = int(np.argmax((tau < float(OPT['--tau'])) & have)); y = np.log(tau[i0:]+1e-300); n = len(y)
        # (groups of shells: half by ln(tau), half by number, so that the optically thin outside is not one row)
        z = .7*(y[0]-y)/max(y[0]-y[-1], 1e-9)+.3*np.arange(n)/n; gr = np.minimum((z*int(OPT['--rows'])).astype(int), int(OPT['--rows'])-1)
        print('\n=== %s: time %.6g s, %d MeshBlocks; %d shells from tau = %.3g (r = %.4g cm, the rays start at %.4g cm)' % (name, s.time, s.nmb, n, tau[i0], r[i0], r[int(np.argmax(have))]))
        columns(Q); ref = None; run = 0.
        for p, lab in enumerate(('all cells', 'smooth half', 'clumpy half')):
            print('  %s\n    r (cm)    tau      shells | %% of cells w = 0, between, 1 | E/J - 1: of sums, mean | R, source (S = E), R - source; running sum of the last | fluxes: T, K, solve, rays; rays/solve | contrast of ln rho, median' % lab); run = 0.
            for k in range(int(OPT['--rows'])):
                i = i0+np.where(gr == k)[0]
                if not len(i) or not u['n'][p][i].sum() > 0: continue
                S = lambda c: u[c][p][i]; N = S('n').sum(); ii = S('nR') > 0; a = [np.sum(S(c)[ii]/S('nR')[ii]) for c in ('R', 'S')]; run += a[0]-a[1]; j = S('a') > 0; fl = [np.mean(S(c)[j]/S('a')[j]*(U[0, COL.index('nq')][i][j]/S('a')[j]*0+r[i][j]**2)) if j.any() else np.nan for c in ('T', 'K', 'sol', 'ray')]
                if ref is None: ref = fl[2]
                print('    %.4e %8.2e %4d | %5.1f %5.1f %5.1f | %+.4f %+.4f | %+.1e %+.1e %+.1e %+.4f | %.3f %.3f %.3f %.3f; %.4f | %.3f' % ((r[i].mean(), np.exp(np.log(tau[i]).mean()), len(i))+tuple(100*S(c).sum()/N for c in ('w0', 'wm', 'w1'))+(S('E').sum()/S('J').sum()-1, S('q').sum()/N, a[0], a[1], a[0]-a[1], run)+tuple(x/ref for x in fl)+(fl[3]/fl[2], ct[0, i].mean())))
        sys.stdout.flush()
if __name__ == '__main__': main()
