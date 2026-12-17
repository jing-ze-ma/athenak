"""How steep is the gas inside one cell, and what does the well-balanced walk make of it?

  python3 steep_cells.py <dir with bin_convert.py> <hydro_w dump> [opacity table]

Read only. All numbers come from the dump's own header (star_gm, gamma, temp_unit_kelvin,
dfloor, wb_rmax); without an opacity table the one named there is tried, else tau = -1.
x = ln(ratio over HALF a cell): "p", "rho" from the gas's own neighbours (i-1, i+1);
"walk" = rho g_eff dr/(2 p), what the hydrostatic walk sees (g_eff = <-p dln p/dr>/<rho> of
the shell, the gravity less the light force the gas feels, if the shell is at rest).  The walked weight of a cell is
sinh(x)/x times its true weight; above x = ln 10 the walk is flattened (wb_guard).
"""
import sys
import types
import numpy as np
sys.path.insert(0, sys.argv[1])
try:
    import h5py  # noqa: F401
except ImportError:   # (bin_convert imports it; reading a dump does not use it)
    sys.modules['h5py'] = types.ModuleType('h5py')
import bin_convert  # noqa: E402

d = bin_convert.read_binary(sys.argv[2])


def par(key, default=None):
    v = [h.split('=', 1)[1].split('#')[0].strip() for h in d['header']
         if '=' in h and h.split('=', 1)[0].strip() == key]
    return v[0] if v else default


gm, gam = float(par('star_gm')), float(par('gamma', '1.6666666666666667'))
tk, dfl = float(par('temp_unit_kelvin')), float(par('dfloor', '0'))
rmx = float(par('wb_rmax', '0')) or 1e99
tab = sys.argv[3] if len(sys.argv) > 3 else par('star_opac_table')
try:
    g = [q for q in open(tab) if q.startswith('#')][-2].split()[1:]
    nT, nD, lT, dT, lD, dD = int(g[0]), int(g[1]), *map(float, g[2:6])
    K = np.loadtxt(tab).reshape(nT, nD)

    def kap(T, r):
        a = np.clip((np.log10(T) - lT)/dT, 0, nT - 1.001)
        b = np.clip((np.log10(r) - lD)/dD, 0, nD - 1.001)
        i, j = a.astype(int), b.astype(int)
        a, b = a - i, b - j
        return 10**((1-a)*((1-b)*K[i, j] + b*K[i, j+1])
                    + a*((1-b)*K[i+1, j] + b*K[i+1, j+1]))
except Exception as err:
    print('no opacity table:', repr(err)[:90])
    kap = None

# chains of blocks along r
ch = {}
for b, (l1, l2, l3, lev) in enumerate(d['mb_logical']):
    ch.setdefault((lev, l2, l3), []).append((l1, b))
out = []
for key, bl in ch.items():
    bl.sort()
    run = [[bl[0]]]
    for q in bl[1:]:
        if q[0] == run[-1][-1][0] + 1:
            run[-1].append(q)
        else:
            run.append([q])
    for rr in run:
        ids = [q[1] for q in rr]
        if 'mb_x1f' in d:
            xf = np.concatenate([d['mb_x1f'][b][:-1] for b in ids]
                                + [d['mb_x1f'][ids[-1]][-1:]])
        else:
            n = d['mb_data']['dens'][0].shape[-1]
            xf = np.concatenate([np.linspace(*d['mb_geometry'][b][:2], n + 1)[:-1]
                                 for b in ids] + [d['mb_geometry'][ids[-1]][1:2]])
        rho = np.concatenate([d['mb_data']['dens'][b] for b in ids], -1).astype(float)
        p = np.concatenate([d['mb_data']['eint'][b] for b in ids], -1)*(gam - 1.)
        out.append((xf, rho, p))

# shell means per radial cell (all levels), tau from outside
cells = {}
for xf, rho, p in out:
    for i in range(len(xf) - 1):
        c = cells.setdefault(round(np.log(0.5*(xf[i] + xf[i+1]))*1e6), [0, 0, 0, 0, 0, 0, 0])
        k = kap(np.maximum(p[..., i]/rho[..., i]*tk, 1.), rho[..., i]) if kap else 0*rho[..., i]
        c[0] += rho[..., i].size
        c[1] += rho[..., i].sum()
        c[2] += p[..., i].sum()
        c[3] += (k*rho[..., i]).sum()
        c[4], c[5] = 0.5*(xf[i] + xf[i+1]), xf[i+1] - xf[i]
        if 0 < i < len(xf) - 2:   # (else the neighbour shell's value, below)
            dx = 0.5*(xf[i+1] + xf[i+2] - xf[i] - xf[i-1])
            c[6] -= (p[..., i]*np.log(p[..., i+1]/p[..., i-1])).sum()/dx
ks = sorted(cells)
N, sr, sp, sk, R, D, gp = np.array([cells[k] for k in ks]).T
sr, sp, sk = sr/N, sp/N, sk/N
tau = np.cumsum((sk*D)[::-1])[::-1] - 0.5*sk*D if kap else -np.ones_like(R)
ig = gp != 0.
geff = np.interp(R, R[ig], (gp/N/sr)[ig])

A = []
for xf, rho, p in out:
    dr = xf[1:] - xf[:-1]
    r = 0.5*(xf[1:] + xf[:-1])
    if len(r) < 3:
        continue
    s = slice(1, -1)
    w = 0.5*dr[s]/(r[2:] - r[:-2])
    xp = np.abs(np.log(p[..., 2:]/p[..., :-2]))*w
    xr = np.abs(np.log(rho[..., 2:]/rho[..., :-2]))*w
    ge = np.interp(r[s], R, geff)
    xw = rho[..., s]*np.abs(ge)*dr[s]/(2*p[..., s])
    ok = (rho[..., s] > 1.5*dfl) & (rho[..., 2:] > 1.5*dfl) & (r[s] < rmx)
    bc = np.broadcast_to
    A.append(np.array([q[ok] for q in (xp, xr, xw, bc(r[s], ok.shape), bc(ge, ok.shape),
                                       bc(np.interp(r[s], R, tau), ok.shape),
                                       bc(dr[s], ok.shape))]))
xp, xr, xw, r, ge, t, dr = np.concatenate(A, 1)
g0 = gm/r**2
y = np.minimum(xw, np.log(10.))
f = np.where(y > 1e-3, np.sinh(y)/np.maximum(y, 1e-3) - 1, y**2/6)
f = np.where(xw > np.log(10.), 0., f)
print('%s t %.4g cycle %d | gas cells %d of radius < %.4g' %
      (par('basename'), d['time'], d['cycle'], r.size, rmx))
for nm, x in (('p', xp), ('rho', xr), ('walk', xw)):
    i = np.argmax(x)
    print('x(%-4s) max %.3f (ratio %.2f) at r %.4e tau %.2g | 99.9%% %.3f | 99%% %.3f | '
          'cells ratio > 2: %d, > 3: %d, > 10: %d' %
          (nm, x[i], np.exp(min(x[i], 99.)), r[i], t[i], np.quantile(x, .999), np.quantile(x, .99),
           (x > np.log(2)).sum(), (x > np.log(3)).sum(), (x > np.log(10)).sum()))
print('tau zone      cells   x(p) med/99%/max    x(walk) med/99%/max   walked/true weight -1:'
      ' med/99%/max   the same in g: med/99%/max   g_eff/g   light force/g   dr')
for a, b in ((1e4, 1e99), (1e3, 1e4), (100, 1e3), (30, 100), (10, 30), (3, 10), (1, 3),
             (.3, 1), (.1, .3), (.01, .1), (1e-3, .01), (-2, 1e-3)):
    s = (t >= a) & (t < b)
    if not s.any():
        continue
    q = [tuple(np.quantile(z[s], (.5, .99, 1.))) for z in (xp, xw, f, f*np.abs(ge)/g0)]
    m = np.median(ge[s]/g0[s])
    print('%6.0e-%6.0e %8d  %.3f %.3f %.3f   %.3f %.3f %.3f   %.1e %.1e %.1e   '
          '%.1e %.1e %.1e   %7.3f %7.3f   %.2e' %
          ((max(a, 0), b, s.sum()) + q[0] + q[1] + q[2] + q[3] + (m, 1-m, np.median(dr[s]))))
