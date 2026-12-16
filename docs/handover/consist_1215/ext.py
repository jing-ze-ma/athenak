# CONSIST ext.py: extend a star_vet IC column (7 cols: r rho eint F_r E T F_MLT/F, cgs)
# INWARD below its first row by integrating HSE + radiative diffusion (constant L_r of the
# first row), ideal gas (deck mu, gamma 5/3) + radiation pressure, the deck's Rosseland
# table, dGm/dr = 4 pi G r^2 rho.  Rows above the first row are copied unchanged.
# python ext.py IN OUT TABLE MU GM X1MIN RB GRAV   (GRAV = const: g = GM/r^2, the deck's
# fixed problem/star_gm | column: g = G m(r)/r^2, problem/star_gm_column = true)
# GM = G m(X1MIN) (the deck's star_gm); RB = the new innermost radius (cm)
import sys, numpy as np
from scipy.integrate import solve_ivp
fi, fo, tab = sys.argv[1], sys.argv[2], sys.argv[3]
mu, gm1, x1min, rb = (float(v) for v in sys.argv[4:8])
gcol = (sys.argv[8] == 'column')
KB, MU_, A, C, G = 1.380649e-16, 1.66054e-24, 7.5657332e-15, 2.99792458e10, 6.67408e-8
GAM = 5.0/3.0
# Rosseland table: grid nT nD lTmin dlT lDmin dlD, then log10 kappa, T slowest
al = open(tab).read().splitlines()
gl = [l.lstrip('#').split() for l in al if len(l.lstrip('#').split()) == 6]
nT, nD = int(gl[0][0]), int(gl[0][1])
lT0, dlT, lD0, dlD = (float(v) for v in gl[0][2:6])
vals = [l for l in al if not l.startswith('#') and len(l.split()) == 1]
K = np.array([float(l) for l in vals[:nT*nD]]).reshape(nT, nD)


def kap(T, rho):
    x = (np.log10(T) - lT0)/dlT
    y = (np.log10(rho) - lD0)/dlD
    i = int(min(max(np.floor(x), 0), nT - 2))
    j = int(min(max(np.floor(y), 0), nD - 2))
    fx, fy = x - i, y - j
    v = ((1 - fx)*(1 - fy)*K[i, j] + fx*(1 - fy)*K[i+1, j] + (1 - fx)*fy*K[i, j+1] +
         fx*fy*K[i+1, j+1])
    return 10.0**v


hdr = [l for l in open(fi) if l.startswith('#')]
c = np.loadtxt(fi, comments='#')
r0, d0, e0, f0, E0, t0, fm0 = c[0]
lr = 4*np.pi*r0*r0*f0
# G m(r0) from G m(x1min) minus the column's shell mass between r0 and x1min
sel = c[:, 0] <= x1min
rs, ds = c[sel, 0], c[sel, 1]
gm0 = gm1 - G*np.trapz(4*np.pi*rs*rs*ds, rs) - G*4*np.pi*x1min**2*ds[-1]*(x1min - rs[-1])


def rhs(r, y):
    pg, T, gm = y
    rho = pg*mu*MU_/(KB*T)
    k = kap(T, rho)
    dT = -3*k*rho*lr/(4*np.pi*r*r)/(4*A*C*T**3)
    dpt = -rho*(gm if gcol else gm1)/(r*r)
    return [dpt - 4.0/3.0*A*T**3*dT, dT, G*4*np.pi*r*r*rho]


# check: the column's own state is the ideal gas of this mu
q = c[:, 2]/(c[:, 1]*c[:, 5])   # eint/(rho T): constant for an ideal gas of fixed mu
st = c[:, 1] > 1e3*c[:, 1].min()
print('%s: eint/(rho T) spread %.2e (eint units / cgs P/(g-1): %.4e), |E/aT^4 - 1| %.2e' % (
    fi.split('/')[-1], q[st].max()/q[st].min() - 1,
    q[0]/(KB/(mu*MU_)/(GAM - 1)), np.max(abs(c[st, 4]/(A*c[st, 5]**4) - 1))))
# validation: integrate inward through the column itself, x1min row -> r0
i1 = int(np.argmin(abs(c[:, 0] - x1min)))
y1 = [c[i1, 1]*KB*c[i1, 5]/(mu*MU_), c[i1, 5], gm1]
lr_save = lr
lr = 4*np.pi*c[i1, 0]**2*c[i1, 3]
sv = solve_ivp(rhs, (c[i1, 0], r0), y1, method='DOP853', rtol=1e-10, atol=[1e-30, 1e-30, 1e-10])
pv, tv = sv.y[0, -1], sv.y[1, -1]
dv = pv*mu*MU_/(KB*tv)
print('  validation x1min row -> r0: T %.3e rho %.3e relative to the column' % (
    tv/t0 - 1, dv/d0 - 1))
lr = lr_save
# the extension
dr = c[1, 0] - c[0, 0]
n = int(np.ceil((r0 - rb)/dr))
rr = r0 - dr*np.arange(1, n + 1)
def ev(r, y):   # stop past the Rosseland table top (log rho 0)
    return y[0]*mu*MU_/(KB*y[1]) - 0.95


ev.terminal = True
s = solve_ivp(rhs, (r0, rr[-1]), [d0*KB*t0/(mu*MU_), t0, gm0], t_eval=rr, method='DOP853',
              rtol=1e-11, atol=[1e-30, 1e-30, 1e-10], events=ev)
n = len(s.t)
rr = rr[:n]
pg, T, gmr = s.y
rho = pg*mu*MU_/(KB*T)
# the deepest physical depth: stop at the first row (inward) past the table edges
# (rho > 0.9, log T > 7.95) or with nabla >= nabla_ad (convective)
pt0 = pg + A*T**4/3
nab0 = np.gradient(np.log(T), np.log(pt0))
be0 = pg/pt0
nad0 = 2*(4 - 3*be0)/(32 - 24*be0 - 3*be0*be0)
bad = (rho > 0.9) | (np.log10(T) > 7.95) | (nab0 >= nad0)
why = ''
if bad.any():
    k = int(np.argmax(bad))
    why = ('table rho' if rho[k] > 0.9 else ('table T' if np.log10(T[k]) > 7.95 else
                                            'nabla >= nabla_ad'))
    n = k
    rr, pg, T, gmr, rho = rr[:n], pg[:n], T[:n], gmr[:n], rho[:n]
print('  stop: %s' % (why if why else 'reached RB'))
new = np.column_stack([rr, rho, e0*rho*T/(d0*t0), lr/(4*np.pi*rr*rr), A*T**4, T,
                       np.full(n, fm0)])[::-1]
pt = pg + A*T**4/3
nab = np.gradient(np.log(T), np.log(pt))
be = pg/pt
nad = 2*(4 - 3*be)/(32 - 24*be - 3*be*be)
out = np.vstack([new, c])
with open(fo, 'w') as f:
    f.writelines(hdr)
    f.write('# CONSIST ext.py: %d rows prepended below r %.10e down to r_b %.10e: inward '
            'RK (DOP853) HSE + radiative diffusion, L_r %.8e (first row), ideal gas mu %.5f '
            'gamma 5/3 + a T^4/3, kappa_R %s, G m(x1min %.6e) %.10e, gravity %s; rows above '
            'unchanged\n' % (n, r0, rr[-1], lr, mu, tab.split('/')[-1], x1min, gm1,
                              'G m(r)/r^2' if gcol else 'GM/r^2 (GM fixed)'))
    for row in out:
        f.write(' '.join('%.12e' % v for v in row) + '\n')
print('  %d rows to r_b %.6e: G m(r_b) %.6e, L_r/(4 pi r_b^2) %.6e, T_b %.4e rho_b %.4e, '
      'max nabla/nabla_ad %.3f, beta_min %.3f' % (n, rr[-1], gmr[-1], lr/(4*np.pi*rr[-1]**2),
                                                   T[-1], rho[-1], np.max(nab/nad), be.min()))
print('  table edge: new rows log T max %.3f (table top %.3f), log rho max %.3f (top %.3f)%s' % (
    np.log10(T.max()), lT0 + dlT*(nT - 1), np.log10(rho.max()), lD0 + dlD*(nD - 1),
    '  OUTSIDE' if (np.log10(T.max()) > lT0 + dlT*(nT - 1) or
                    np.log10(rho.max()) > lD0 + dlD*(nD - 1)) else ''))
