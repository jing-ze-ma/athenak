# BSGIC mk209.py: (1) ideal-gas EOS dump at the MESA envelope mu, (2) the RADIATIVE-only re-integration of
# profile209 (L. Ma's BSG, model 209) written in cgs6 format (r T rho m kappa F_r) for tools/ic_star mode mesa.
# Radiative column: from MESA's P, T, m at r0 = 17 Rsun (zone centres) outward:
#   dlnP/dr = -G m rho/(r^2 P), dlnT/dr = -3 kappa rho L(r)/(16 pi a c T^4 r^2), dm/dr = 4 pi r^2 rho,
#   rho from OUR EOS (P - aT^4/3 = rho k T/(mu m_u)), kappa = OUR kappa_R table, L(r) = MESA luminosity.
import sys, numpy as np
from scipy.integrate import solve_ivp
sys.path.insert(0, '/scratch/jma/atmos/icC/tree/tools/ic_star')
from icstd import mesa as MS, micro as MI
W = '/scratch/jma/bsgic'
PROF = '/scratch/jma/profile209.data'
ROSS = '/scratch/jma/auditfm/in/fp/bsg/rosseland_mesakap_gs98_x0.70_z0.008.txt'
KB, MU_ = 1.380649e-16, 1.66054e-24
A, C, G = MI.A_RAD_, MI.CL, MI.G_CODE
RS = MS.RSUN_MESA
me = MS.read(PROF, 'mesa')
lines = open(PROF).read().splitlines(); nm = lines[5].split()
d = np.loadtxt(PROF, skiprows=6); col = {k: d[:, i] for i, k in enumerate(nm)}
R = 10**col['logR']*RS
env = (R > 18*RS) & (R < 45*RS)
mu = round(float(np.mean(col['mu'][env])), 3)
print('MESA envelope (18-45 Rsun) mu mean %.5f -> EOS mu %.3f; X %.4f Y %.4f Z %.5f; header initial_z 0.02'
      % (np.mean(col['mu'][env]), mu, col['x_mass_fraction_H'][env].mean(),
         col['y_mass_fraction_He'][env].mean(), col['z_mass_fraction_metals'][env].mean()))
# ---- (1) EOS dump: same grid/format as /scratch/jma/atmos/icC/eos_ideal_mu0.62.txt
fe = '%s/eos_ideal_mu%.3f.txt' % (W, mu)
nx, ny, x0, dx, y0, dy = 1301, 301, -24.0, 0.02, 2.5, 0.02
with open(fe, 'w') as o:
    o.write('# ideal gas mu %.3f gamma 5/3 (BSGIC, profile209 envelope mu): log10 e/rho, log10 p/rho\n'
            '# grid: nx ny xmin dx ymin dy (x = log10 rho, y = log10 T, y slowest)\n'
            '# %d %d %.6f %.6f %.6f %.6f\n# ideal\n# -\n# columns: le lp\n' % (mu, nx, ny, x0, dx, y0, dy))
    for j in range(ny):
        lp = np.log10(KB*10**(y0 + j*dy)/(mu*MU_)); le = lp + np.log10(1.5)
        o.write(('%.10f %.10f\n' % (le, lp))*nx)
print('EOS dump', fe)
# ---- (2) radiative column: INWARD (the outward radiative integration from MESA's base is the unstable direction:
# it runs to a 6.2e5 K isotherm by 30 Rsun). Eddington grey atmosphere T^4 = 3/4 Teff^4 (tau + 2/3) from tau 1e-4
# to tau 10 (in tau: dP/dtau = g/kappa, dr/dtau = -1/(kappa rho)), then diffusion + HSE inward in r to 17 Rsun.
# R_ph (tau 2/3) is SHOT so that P_tot at the wall (20 Rsun) = MESA's P there; M_tot, L = MESA (L(r) of MESA).
st = MI.Star(1.0, 1.0, 1.0, fe, ROSS, -21, 2.0, 0.0, 1e-4, 1e-3, verbose=False)
from scipy.optimize import brentq
rc, Tm, rhom, mm, Lm = me['rc'], me['T'], me['rho'], me['m'], me['L']
Mt, LT = me['M_tot'], me['L_ph']
Lof = lambda r: np.interp(r, me['r'], Lm, right=LT)
mof = lambda r: np.interp(r, me['r'], mm, right=Mt)        # MESA m(r) (envelope mass 0.17 Msun above 20 Rsun)
def rho_of(P, T):
    pg = P - A*T**4/3.0
    if pg <= 0: raise ValueError('P_gas <= 0')
    return pg*mu*MU_/(KB*T)
rw = 20.0*RS
Pw = float(np.exp(np.interp(rw, rc, np.log(me['P']))))
def column(Rph, full=False):
    Teff = (LT/(4*np.pi*Rph**2*MI.SIG))**0.25
    Tt = lambda tau: (0.75*Teff**4*(tau + 2.0/3.0))**0.25
    t0 = 1e-4
    def rt(tau, y):          # y = lnP, r
        P = np.exp(y[0]); T = Tt(tau); rho = rho_of(P, T); k = st.kap(T, rho)
        return [G*mof(y[1])/y[1]**2/(k*P), -1.0/(k*rho)]
    rtop = Rph
    for _ in range(3):
        g0 = G*Mt/rtop**2; P0 = A*Tt(t0)**4/3.0
        P0 += max(g0*(1 - st.kap(Tt(t0), 1e-13)*LT/(4*np.pi*C*G*Mt)), 0.01*g0)*t0/st.kap(Tt(t0), 1e-13)
        s1 = solve_ivp(rt, (t0, 10.0), [np.log(P0), rtop], rtol=1e-10, atol=1e-12, dense_output=True)
        rtop += Rph - s1.sol(2.0/3.0)[1]
    y = s1.y[:, -1]; r1 = y[1]
    def rr_(r, z):           # z = lnP, lnT
        P, T = np.exp(z[0]), np.exp(z[1]); rho = rho_of(P, T); k = st.kap(T, rho)
        return [-G*mof(r)*rho/(r*r*P), -3*k*rho*Lof(r)/(16*np.pi*A*C*T**4*r*r)]
    s2 = solve_ivp(rr_, (r1, 17.0*RS), [y[0], np.log(Tt(10.0))], method='LSODA', rtol=1e-10, atol=1e-12,
                   dense_output=True)
    if not full:
        return float(s2.sol(rw)[0]) - np.log(Pw)
    return s1, s2, Tt, rtop
Rs = np.linspace(46, 60, 15)*RS
f = []
for R_ in Rs:
    try: f.append(column(R_))
    except Exception as e: f.append(np.nan)
f = np.array(f); print('shoot scan R_ph/Rsun, ln(P_w/P_MESA):', ' '.join('%.1f:%.3f' % (a/RS, b) for a, b in zip(Rs, f)))
j = np.where(np.isfinite(f[:-1]) & np.isfinite(f[1:]) & (np.sign(f[:-1]) != np.sign(f[1:])))[0][0]
Rph = brentq(column, Rs[j], Rs[j+1], xtol=1e-6*RS)
s1, s2, Tt, rtop = column(Rph, True)
print('R_ph(radiative) %.5f Rsun (MESA photosphere_r 50.5657), Teff %.1f K' % (Rph/RS, Tt(-2.0/3.0 + 4.0/3.0*0 + 0.0)*0 + (LT/(4*np.pi*Rph**2*MI.SIG))**0.25))
ri = np.exp(np.arange(np.log(17.0*RS), np.log(s2.t[0]), 2e-4))
Z = s2.sol(ri); P, T = np.exp(Z[0]), np.exp(Z[1])
taus = np.exp(np.linspace(np.log(10.0), np.log(1.0001e-4), 400))[1:]
Y = s1.sol(taus); ra, Pa, Ta = Y[1], np.exp(Y[0]), Tt(taus)
rr = np.concatenate([ri, ra]); P = np.concatenate([P, Pa]); T = np.concatenate([T, Ta])
rho = np.array([rho_of(p, t) for p, t in zip(P, T)]); k = st.kap(T, rho)
m = mof(rr); F = Lof(rr)/(4*np.pi*rr**2)
fo = '%s/prof209_rad_cgs6.txt' % W
np.savetxt(fo, np.c_[rr, T, rho, m, k, F], fmt='%.12e',
           header='r[cm] T[K] rho[g/cc] M[g] kappa F_r -- BSGIC radiative-only column of profile209 (md5 ecf601a1): '
                  'Eddington grey atmosphere + inward diffusion/HSE to 17 Rsun, R_ph %.5f Rsun shot to P_tot(20 Rsun) = MESA; '
                  'EOS ideal mu %.3f, kappa %s, L(r) and m(r) MESA' % (Rph/RS, mu, ROSS.split('/')[-1]))
for x in (20, 25, 30, 35, 38, 40, 42, 44, 45, 46, 48, 50):
    i = np.argmin(abs(rr - x*RS))
    print('%5.1f Rsun T %.4e rho %.4e (MESA T %.4e rho %.4e) kap %.3f Gamma %.3f' % (
        x, T[i], rho[i], np.exp(np.interp(rr[i], rc, np.log(Tm))), np.exp(np.interp(rr[i], rc, np.log(rhom))),
        k[i], k[i]*Lof(rr[i])/(4*np.pi*C*G*m[i])))
print('wrote', fo, 'rows', rr.size)
