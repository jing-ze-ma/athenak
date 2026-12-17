"""star_thin.py: thin cells and the open top of a rad_vet star, from its restart files alone (reads only, no run, no GPU).

usage:  python3 star_thin.py [--proc N] [--every K] [--tau T] --grid ANY_vet_DUMP.bin FILE1.rst [FILE2.rst ...]
  files of ONE star, in time order (two or more: part 2 also says whether the same cells stand out again)
  --grid   any .bin dump of the same run (vet, hydro_w, vet_face): only its grid is read
  --proc   processes, one MeshBlock each at a time (default 4; needs about 35 x 8 bytes per cell of a block each)
  --tau    part 1 looks at faces whose two cells are both thinner than T (default 0.2; 2 also takes t9's blend layer)
  --every  read every K-th MeshBlock only (default 1)
needs python3 and numpy; athpack.py and bin_convert.py (vis/python of the run's source) in the same directory

Restart files of layout version 11 (sdirk2) with the rays; spherical-polar or cubed sphere.
part 1, faces whose two cells are both thinner than T optical depths along the face's normal:
  D = |F_ray - F_mem|/(c E), F_ray the rays' face flux (over J), F_mem the face's flux memory, E and J of the donor cell
  w = blend weight, rebuilt: g = max(|H|/J, exp(-tau) C1/1.5) of the larger side, w = 3z^2 - 2z^3, z = (g - 0.3)/0.3
      (not stored in the file; here kappa = 0.34 cm^2/g and no gas velocity, so w is approximate:
      on a t9 file its shell means are within 0.03 of the code's, single cells within 0.25)
  scatter of E = E over the mean of its 8 lateral neighbours - 1 (inner cells of each MeshBlock)
part 3, E/J beside the mesh's own x2, x3 walls (spherical-polar only)
part 2, E against the rays' own J in the last 5 shells below the open top and in 5 shells farther in"""
import os, struct, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import athpack
TAUMAX, KAPPA, C = 0.2, 0.34, 2.99792458e10
def rst40(b):
    q = np.frombuffer(b, np.uint8).reshape(-1, 5).astype(np.uint64); u = sum(q[:, i] << np.uint64(8*i) for i in range(5)); a = u & np.uint64(0x7fffffffff)
    return (np.where(a == 0, np.uint64(0), (a << np.uint64(21))+np.uint64(896 << 52)) | ((u >> np.uint64(39)) << np.uint64(63))).view('<f8')
class Rst:
    def __init__(s, name):
        s.r = athpack.Records(name); s.fp = open(name, 'rb'); h = s.fp.read(s.r.start); s.h = h; i = h.index(b'<par_end>')+10; s.par = {}; blk = ''
        for l in h[:i].decode('latin1').splitlines():
            l = l.split('#')[0].strip()
            if l.startswith('<'): blk = l.strip('<>')
            elif '=' in l: k, v = l.split('=', 1); s.par[blk+'/'+k.strip()] = v.strip()
        s.nmb, s.root = struct.unpack('<2i', h[i:i+8]); t = h.index(b'M1TIME2A', i); ver, s.nt2s = struct.unpack('<2i', h[t+16:t+24]); s.pred = struct.unpack('<3d', h[t+24:t+48]); nb, = struct.unpack('<Q', h[t+8:t+16]); n = 0; bl = h[t+48:t+16+nb]
        flt = bool(ver & 0x100); nch = (nb-32)//(36 if flt else 32); s.box = [struct.unpack('<Q6i', bl[32*q:32*q+32]) for q in range(nch)]; s.bt = [struct.unpack('<i', bl[32*nch+4*q:32*nch+4*q+4])[0] if flt else 0 for q in range(nch)]; s.ver = ver & 0xff
        p = t+16+nb; after = 0
        while p < len(h)-8 and h[p:p+6].isalnum() and h[p:p+8] != b'':
            mg = h[p:p+8]; m, = struct.unpack('<Q', h[p+8:p+16])
            if m > 1 << 24: break
            v = struct.unpack('<%di' % (m//4), h[p+16:p+16+m//4*4])
            if mg[:4] == b'M1AU' or b'ABE' in mg: pass
            elif b'EINT' in mg or b'IENT' in mg: after += v[0]+v[1]
            else: after += v[1]
            s.after = after; p += 16+m; n += 1; pass
        s.after = after; s.off = []; o = 0
        for b, f in zip(s.box, s.bt):
            s.off.append(o); s.nby = None; m = max(0, b[4]-b[1]+1)*max(0, b[5]-b[2]+1)*max(0, b[6]-b[3]+1); e = {0: 8, 1: 4, 5: 5}[f]; o += (m*e+7)//8
        s.nrec = o; s.size, = struct.unpack('<Q', h[-8:])
    def ch(s, m, c):
        b, f = s.box[c], s.bt[c]; sh = (b[4]-b[1]+1, b[5]-b[2]+1, b[6]-b[3]+1); a = np.full(s.n, -1. if b[0] else 0.)
        if min(sh) <= 0: return a
        e = {0: 8, 1: 4, 5: 5}[f]; k = s.r.get(m*s.size+s.t2+8*s.off[c], e*sh[0]*sh[1]*sh[2]); v = rst40(k) if e == 5 else np.frombuffer(k, '<f4' if e == 4 else '<f8'); a[b[1]:b[4]+1, b[2]:b[5]+1, b[3]:b[6]+1] = v.reshape(sh); return a
def pc(v): return '%.3f %.3f %.3f' % (np.median(v), np.percentile(v, 90), v.max()) if v.size else '-'
def setup(name):
    s = Rst(name); P = s.par; g = s.g = int(P.get('mesh/nghost', 2)); nm = [int(P['meshblock/nx%d' % d]) for d in (1, 2, 3)]; s.n = (nm[2]+2*g, nm[1]+2*g, nm[0]+2*g); s.cell = 8*s.n[0]*s.n[1]*s.n[2]; s.t2 = s.size-(s.after+s.nt2s)*s.cell
    if s.ver != 11 or (8*s.nrec+s.cell-1)//s.cell != s.nt2s: raise SystemExit('%s: layout not understood (version %d, %d channels); nothing read' % (name, s.ver, len(s.box)))
    s.cub = P.get('mesh/use_cubed_sphere', 'false') == 'true'; small = [q for q, f in enumerate(s.bt) if f]; s.q0 = None
    # (the two moment records, nq channels each, then a channel t^n, t of the second one, flags 0|1, 1, 0|1, 0 ...)
    def test(q0, nq):
        c = q0+2*nq
        if q0 < 8 or c+8 > len(s.box) or s.box[c][0] or s.box[c][3] > 1 or not 3 <= s.box[c][6] <= 4: return False
        v = s.ch(0, c)[0, 0, :5]
        if not (0 <= v[0] < v[1] and v[2] in (0., 1.) and v[3] == 1. and v[4] in (0., 1.)): return False
        J = s.ch(0, q0+nq+22); k = J > 0     # (the second record's J, and D11 + D22 + D33 = 1)
        return k.sum() > 100 and np.median(np.abs(sum(s.ch(0, q0+nq+i) for i in range(3))[k]/J[k]-1)) < 1e-3
    if small: u = next((q for q in range(small[0], len(s.bt)) if not s.bt[q]), small[0]); L = [(small[0], (u-small[0])//2)]
    else: L = [(q0, nq) for q0 in range(8, 60) for nq in (50, 56, 59, 65, 48, 49, 51, 54, 55, 57, 58)]
    for q0, nq in L:
        if test(q0, nq): s.q0, s.nq = q0, nq; break
    if s.q0 is None: raise SystemExit(name+': the ray moments were not found; nothing read')
    s.m0 = s.q0+2*s.nq+2; fl = s.ch(0, s.m0-2)[0, 0, :5]
    s.time, s.dt = fl[1], s.pred[1] if s.pred[1] > 0 else fl[1]-fl[0]; return s
def block(job):
    name, m, xf = job; s = setup(name); g = s.g; A = (slice(g, -g),)*3; f = lambda n: s.ch(m, s.q0+s.nq+n)[A]; J = f(22); bad = ~(J > 0); J = np.where(bad, np.nan, J); E = s.ch(m, s.m0-1)[A]; rho = np.frombuffer(s.r.get(m*s.size, s.cell), '<f8').reshape(s.n)[A]
    x1, x2, x3 = xf; r = .5*(x1[1:]+x1[:-1]); dr = np.diff(x1); th = .5*(x2[1:]+x2[:-1]); one = np.ones(J.shape); d = [dr*one, r*np.diff(x2)[:, None]*one, r*np.diff(x3)[:, None, None]*one]
    if s.cub: d[1], d[2] = d[1]*np.pi/4, d[2]*np.pi/4
    else: d[2] = d[2]*np.sin(th)[:, None]
    H = np.sqrt(sum((f(6+a)+f(9+a))**2 for a in range(3)))/J; C1 = f(21)/J; thin = KAPPA*rho*d[0] < TAUMAX; out = dict(n=J.size, nt=int(thin.sum()), nb=int(bad.sum()), F=[])
    for a in range(3):
        ax = 2-a; lo, hi = [slice(None)]*3, [slice(None)]*3; lo[ax], hi[ax] = slice(0, -1), slice(1, None); lo, hi = tuple(lo), tuple(hi)
        tau = KAPPA*rho*d[a]; c1 = np.exp(-tau)*C1/1.5; GH, GC = np.maximum(H[lo], H[hi]), np.maximum(c1[lo], c1[hi]); G = np.maximum(GH, GC); z = np.clip((G-.3)/.3, 0, 1); w = z*z*(3-2*z); Fr = f((31, 23, 35)[a])[hi]; Fm = s.ch(m, s.m0+a)[A][hi]; Jd, Ed = np.where(Fr > 0, J[lo], J[hi]), np.where(Fr > 0, E[lo], E[hi])
        ok = (np.maximum(tau[lo], tau[hi]) < TAUMAX) & np.isfinite(Jd); D = np.abs(Fr/Jd-Fm/(C*Ed)); k = ok & (w > .01) & (w < .99); out['F'].append((int(ok.sum()), int((ok & (w <= .01)).sum()), np.stack([D[k], w[k], (C*s.dt/np.minimum(d[a][lo], d[a][hi]))[k], np.abs(Fr/Jd)[k], np.abs(Fm/(C*Ed))[k], (GC > GH)[k]]).astype('f4'), D[ok & (w <= .01)].astype('f4')))
    n2 = range(-1, 2); M = sum(E[1+a:J.shape[0]-1+a, 1+b:J.shape[1]-1+b] for a in n2 for b in n2 if a or b)/8; e = np.abs(E[1:-1, 1:-1]/M-1); q = thin[1:-1, 1:-1]; out['sc'] = [(r[i], float((e[..., i][q[..., i]]**2).sum()), int(q[..., i].sum()), float(e[..., i][q[..., i]].max())) for i in range(len(r)) if q[..., i].any()]
    # E/J beside the mesh's own x2, x3 walls, by columns from the wall, thin cells, three ranges of radius
    lim = [float(s.par['mesh/x%d%s' % (q, e)]) for q in (2, 3) for e in ('min', 'max')]; near = lambda a, b: abs(a-b) < 1e-9*max(1., abs(b)); q = E/J; out['W'] = []
    for ax, x, l0, l1, lab in ((1, x2, lim[0], lim[1], 'x2'), (0, x3, lim[2], lim[3], 'x3')):
        if s.cub: continue
        n1 = J.shape[ax]; far = np.full(n1, 999); ix = np.arange(n1)
        if near(x[0], l0): far = np.minimum(far, ix)
        if near(x[-1], l1): far = np.minimum(far, n1-1-ix)
        for b in range(len(WCOL)-1):
            c = np.where((far >= WCOL[b]) & (far < WCOL[b+1]))[0][::1 if b < 4 else 5]
            if len(c): u, v = np.take(q, c, ax), np.take(thin, c, ax); rr = np.broadcast_to(r, u.shape); out['W'].append((lab, b, u[v].astype('f4'), rr[v].astype('f4')))
    out['r'] = r; out['top'] = x1[-1]; nx = len(r); lay = [(nx-1-l, l) for l in range(5)]+[(nx-1-l, l) for l in LIN if l < nx]; out['L'] = {l: (r[i], E[..., i].copy(), J[..., i].copy()) for i, l in lay}; return m, out
LIN = (20, 21, 22, 23, 24)
WCOL = (0, 1, 2, 3, 8, 1000)
def main():
    global TAUMAX
    import types, multiprocessing; sys.modules.setdefault('h5py', types.ModuleType('h5py')); import bin_convert
    v = sys.argv[1:]; o = {'--proc': 4, '--every': 1, '--grid': None, '--tau': TAUMAX}
    while v and v[0] in o: o[v[0]] = v[1]; v = v[2:]
    if not v or not o['--grid']: raise SystemExit(__doc__)
    TAUMAX = float(o['--tau']); B = bin_convert.read_binary(o['--grid']); old = None
    for name in v:
        s = setup(name); sh = [int(s.par['meshblock/nx%d' % q]) for q in (1, 2, 3)]; xf = [[np.array(B['mb_x%df' % q][m]) if 'mb_x%df' % q in B else np.linspace(B['mb_geometry'][m][2*q-2], B['mb_geometry'][m][2*q-1], sh[q-1]+1) for q in (1, 2, 3)] for m in range(s.nmb)]
        with multiprocessing.get_context('fork').Pool(int(o['--proc'])) as p: R = dict(p.imap_unordered(block, [(name, m, xf[m]) for m in range(0, s.nmb, int(o['--every']))]))
        Q = list(R.values()); nt = sum(q['nt'] for q in Q); print('\n=== %s: time %.6g s, dt %.4g s, %d of %d MeshBlocks' % (name, s.time, s.dt, len(Q), s.nmb)); print('part 1: %.1f %% of the cells are thinner than %g along r; %d cells without ray light' % (100.*nt/sum(q['n'] for q in Q), TAUMAX, sum(q['nb'] for q in Q)))
        print('  faces   | thin faces, %% with w = 0, with 0 < w < 1 | these: D median 90%% max | w | c dt/dx | |F_ray|/cE  |F_mem|/cE median | %% of them with D > .1 .3 .5 | C1, not |H|/J, decides w in %%, with D > .1 in %% | D where w = 0' .replace('%%', '%'))
        for a, lab in enumerate(('radial', 'x2', 'x3')):
            n, n0 = sum(q['F'][a][0] for q in Q), sum(q['F'][a][1] for q in Q); u = np.concatenate([q['F'][a][2] for q in Q], 1); z = np.concatenate([q['F'][a][3] for q in Q]); md = lambda t: '%.3f' % np.median(t) if t.size else '-'
            print('  %-7s | %d, %.2f, %.2f | %s | %s | %s | %s  %s | %s | %s | %s' % (lab, n, 100.*n0/max(n, 1), 100.*u.shape[1]/max(n, 1), pc(u[0]), pc(u[1]), pc(u[2]), md(u[3]), md(u[4]), ' '.join('%.2f' % (100.*(u[0] > l).mean()) if u.size else '-' for l in (.1, .3, .5)), ('%.2f, %.2f' % (100.*u[5].mean(), 100.*((u[5] > 0) & (u[0] > .1)).mean())) if u.size else '-', pc(z)))
        T = [t for q in Q for t in q['sc']]; rr = np.array([t[0] for t in T]); 
        if rr.size:
            ed = np.exp(np.linspace(np.log(rr.min()*.9999), np.log(rr.max()*1.0001), 7)); print('  scatter of E in thin cells, by radius (rms, max): '+' | '.join('%.3g cm: %.1e %.1e' % (np.sqrt(l*h), np.sqrt(sum(t[1] for t, k in zip(T, w) if k)/max(sum(t[2] for t, k in zip(T, w) if k), 1)), max([t[3] for t, k in zip(T, w) if k] or [0])) for l, h in zip(ed[:-1], ed[1:]) for w in [(rr >= l) & (rr < h)]))
        top = max(q['top'] for q in Q); U = {m: q for m, q in R.items() if q['top'] > top*(1-1e-9)}; now = {}; print('part 2: %d MeshBlocks at the top' % len(U)); print('  shell below the top | r | E/shell median: median 99% max | E/J: median 99% max | cells with E > 3 J (of these E > 0.1 shell median) | share of the shell\'s E - J in them'+(' | again as in the file before' if old else ''))
        for l in list(range(5))+[l for l in LIN if all(l in q['L'] for q in U.values())]:
            E = np.stack([U[m]['L'][l][1] for m in sorted(U)]); J = np.stack([U[m]['L'][l][2] for m in sorted(U)]); md = np.median(E); e = E/md; q = np.where(np.isfinite(J), E/J, np.inf); hot = q > 3; hb = hot & (e > .1); now[l] = hb; d = np.abs(E-np.nan_to_num(J)); f = q[np.isfinite(q)]
            print('  %2d | %.4g | %.3f %.3f %.3f | %.3f %.3f %.3f | %d (%d) of %d | %.3f' % (l+1, U[sorted(U)[0]]['L'][l][0], np.median(e), np.percentile(e, 99), e.max(), np.median(f), np.percentile(f, 99), f.max(), hot.sum(), hb.sum(), hot.size, d[hot].sum()/max(d.sum(), 1e-300))+(' | %d of %d' % ((old[l] & hb).sum(), old[l].sum()) if old and l in old and old[l].shape == hb.shape else ''))
        W = [w for q in Q for w in q['W']]
        if W:
            lo, hi = min(w[3].min() for w in W if w[3].size), max(w[3].max() for w in W if w[3].size); ed = np.exp(np.linspace(np.log(lo*.9999), np.log(hi*1.0001), 5)); print('part 3: E/J in thin cells by columns from the mesh\'s own walls, median (90%%), for r = %s cm' % ' | '.join('%.2g-%.2g' % (a, b) for a, b in zip(ed[:-1], ed[1:])))
            for lab in ('x2', 'x3'):
                for b in range(len(WCOL)-1):
                    u = [w for w in W if w[0] == lab and w[1] == b]
                    if not u: continue
                    v, rr = np.concatenate([w[2] for w in u]), np.concatenate([w[3] for w in u]); print('  %s wall, column %-6s %s' % (lab, '%d' % WCOL[b] if WCOL[b+1]-WCOL[b] == 1 else '%d-%s' % (WCOL[b], WCOL[b+1]-1 if b < 4-0 and WCOL[b+1] < 1000 else 'in'), ' | '.join((lambda g: '%.2f (%.2f)' % (np.median(g), np.percentile(g, 90)) if g.size else '-')(v[(rr >= a) & (rr < c)]) for a, c in zip(ed[:-1], ed[1:]))))
        old = now; sys.stdout.flush()
if __name__ == '__main__': main()
