# acc.py prep|score SETNAME : the suite's own sp tests (geotests.py of the A harness) on A's finished runs; tracks take the runs' chi, S
import sys, os, glob, json, hashlib, types
import numpy as np
V = '/resnick/scratch/jingze/wt_trk/tests/vet_clean'; sys.path.insert(0, V)
import geotests as G, vett
R = '/resnick/scratch/jingze/dbg_1216/runs'; T = '/resnick/scratch/jingze/l3_1220/trk/acc'; W = os.environ.get('TRKW', '/dev/shm/none')
PI = np.pi
def find(test, tag):
    tag = tag.replace('2.0001', '2')
    for a in ('TRKA0', 'TRKA1', 'TRKA2', 'TRKA3'):
        p = '%s/GG_%s/w/%s/%s' % (R, a, test, tag)
        if os.path.isdir(p): return p
    if test == 'geo_exact_sp': return '/none/' + test + '/' + tag   # (passed: the suite deletes its run; the state is a constant)
    raise FileNotFoundError(test + '/' + tag)
def write(fn, rf, ta, dt, dp, top, chi, S, beta=None, bc=None):
    n3, n2, n1 = chi.shape
    with open(fn, 'wb') as f:
        np.array([n1, n2, n3, 0], np.int32).tofile(f); np.array([ta, dt, dp, top], float).tofile(f); np.asarray(rf, float).tofile(f)
        for a in (chi, S): np.ascontiguousarray(a, float).tofile(f)
        (np.zeros((3,) + chi.shape) if beta is None else np.ascontiguousarray(beta, float)).tofile(f)
        (np.zeros((4, n3, n2)) if bc is None else np.ascontiguousarray(bc, float)).tofile(f)
def read(fn):
    with open(fn, 'rb') as f:
        n1, n2, n3, _ = np.fromfile(f, np.int32, 4); U = np.fromfile(f, float, 12*n1*n2*n3).reshape(12, n3, n2, n1); b, tp = np.fromfile(f, float, 2*n2*n3).reshape(2, n3, n2)
    # net outward luminosity through the low / high face of every cell (over 4 pi: J units)
    L1 = np.zeros((n3, n2, n1+1)); L1[..., 1:] += U[7]; L1[..., :-1] -= U[6]; L1[..., 0] += b; L1[..., -1] -= tp
    return U, L1
def memo(fn, name):
    def g(*a, **k):
        h = hashlib.md5(name.encode())
        for x in list(a) + [k[q] for q in sorted(k)]:
            h.update(np.ascontiguousarray(x).tobytes() if isinstance(x, np.ndarray) else (x.g + str(x.n)).encode() if isinstance(x, G.Grid) else repr(x).encode())
        p = '%s/memo/%s.npy' % (T, h.hexdigest())
        if os.path.exists(p): return np.load(p)
        v = fn(*a, **k); np.save(p + '.%d.npy' % os.getpid(), v); os.replace(p + '.%d.npy' % os.getpid(), p); return v
    return g
os.makedirs(T + '/memo', exist_ok=True); os.makedirs(T + '/in', exist_ok=True)
G.trace = memo(G.trace, 't'); G.trace_mean = memo(G.trace_mean, 'tm')
class C:
    def __init__(s, test, setn): s.keys = {}; s.t = test; s.set = setn
    def run(s, deck, tag, o=None, **k):
        tag = tag.replace('2.0001', '2')
        d = find(s.t, tag); s.d = d
        n = tag2 = '%s/in/%s_%s' % (T, s.t, tag)
        if s.set == 'prep':
            v = vett.last_bin(d, 'hydro_w') if deck.startswith('geo') else None
            if deck.startswith('geo'):
                g = {'spf': 'spf'}.get(s.g, s.g); r0, r1 = G.SHELL[g]; gr = G.Grid(g, o['mesh/nx1'])
                rf = r0 + (r1 - r0)*np.arange(gr.n + 1)/gr.n
                write(n, rf, gr.th0, gr.da, gr.da, 0.0, v['dens']*G.KAPPA, (v['eint']/1.5/v['dens'])**4)
            else:
                nn = o['mesh/nx1']; r0, r1 = float(o['mesh/x1min']), float(o['mesh/x1max']); vac = tag == 'vacuum'
                e = np.zeros((nn,)*3); bc = np.zeros((4,) + e.shape[:2]); bc[0] = 1.0
                write(n, r0 + (r1 - r0)*np.arange(nn + 1)/nn, PI/3, PI/3/nn, PI/3/nn, 0.0 if vac else 1.0,
                      np.full(e.shape, 1e-14 if vac else 1.0), np.full(e.shape, 0.0 if vac else 1.0), None, bc)
        return d
def objects(c, g, tag, over, n, sph, steps, t_end=0):
    tag = tag.replace('2.0001', '2')
    c.g = g; d = c.run('geo_objects.athinput', tag, dict(G.geo_keys(g, n)))
    v, h = vett.last_bin(d, 'vet'), vett.last_bin(d, 'hydro_w'); e = v['vet_e']
    if c.set not in ('A', 'prep'): e = read('%s/out/%s_%s_%s' % (T, c.set, c.t, tag))[0][0]
    return G.Grid(g, n), e, h['dens']*G.KAPPA, (h['eint']/1.5/h['dens'])**4, d
G.objects = objects
lb, rj, rjr = vett.last_bin, G.rays_j, G.rays_jr
def trk(d):
    p = d.split('/'); return read('%s/out/%s_%s_%s' % (T, CUR.set, p[-2], p[-1]))
def last_bin(d, var):
    if d.startswith('/none') and CUR.set == 'prep': return {k: np.ones((16,)*3) for k in ('vet_e', 'vet_f1', 'vet_f2', 'vet_f3')}
    if CUR.set in ('A', 'prep') or var != 'vet' or 'geo_exact' not in d: return lb(d, var)
    U, L = trk(d); n = U.shape[-1]; r0, r1 = (1.0, 3.0) if d.endswith('vacuum') else (3.0, 5.0); f = r0 + (r1-r0)*np.arange(n+1)/n
    v3 = (f[1:]**3 - f[:-1]**3)/3; da = PI/3/n; t = PI/3 + da*np.arange(n+1); om = ((np.cos(t[:-1]) - np.cos(t[1:]))*da)[None, :, None]
    dr = (r1-r0)/n; ar = 0.5*(f[1:]**2 - f[:-1]**2); q = lambda a, b, i: (0.5*(a + b))
    F2 = U[9] - np.roll(U[8], -1, 1); F2 = 0.5*(F2 + np.roll(F2, 1, 1)); F3 = U[11] - np.roll(U[10], -1, 0); F3 = 0.5*(F3 + np.roll(F3, 1, 0))
    return {'vet_e': U[0], 'vet_f1': 10*0.5*(L[..., 1:] + L[..., :-1])*dr/v3/om, 'vet_f2': 10*F2/ar/(np.sin(t[:-1] + da/2)*da)[None, :, None], 'vet_f3': 10*F3/ar/da}
vett.last_bin = last_bin
G.rays_j = lambda d: (None if d.startswith('/none') else rj(d)) if CUR.set in ('A', 'prep') else trk(d)[0][0]
G.rays_jr = lambda d: rjr(d) if CUR.set in ('A', 'prep') else trk(d)[0][0]
TESTS = {**{'geo_clump_sp@%g' % q: (lambda c, q=q: G.clump(c, 'sp', faces=('on',), taus=(q,))) for q in (0.5, 1.0, 2.0001, 20.0)},
  'geo_exact_sp': lambda c: G.exact(c, 'sp'), 'geo_wall_sp': lambda c: G.wall(c, 'sp'),
  'geo_clump_sp': lambda c: G.clump(c, 'sp', faces=('on',), taus=(0.5, 1.0, 2.0, 20.0)),
  'geo_shadow_spw': lambda c: G.shadow(c, 'spw'), 'geo_shadow_sp': lambda c: G.shadow(c, 'sp'), 'geo_graze_spw': lambda c: G.graze(c, 'spw'), 'geo_graze_sp': lambda c: G.graze(c, 'sp')}
if __name__ == '__main__':
    setn, tests = sys.argv[1], sys.argv[2].split(',')
    ref = json.load(open(V + '/ref/references.json'))
    for t in tests:
        CUR = C(t.split('@')[0], setn); r = TESTS[t](CUR); lim = ref.get(t.split('@')[0], {}); bad = []
        for kd, cmp in (('max', lambda a, b: a > b), ('min', lambda a, b: a < b)):
            for k, b in dict(lim.get(kd, {}), **(lim.get('max_float', {}) if kd == 'max' else {})).items():
                if k in r and any(cmp(a, b) for a in np.atleast_1d(r[k])): bad.append(k)
        print(setn, 'FAIL' if bad else 'PASS', t, ' '.join('%s %s' % (k, np.array2string(np.atleast_1d(np.asarray(v, float)), precision=4)) for k, v in r.items()), ' <-', bad, flush=True)
