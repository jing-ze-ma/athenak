# BSGIC compare209.py: T(r), rho(r) of profile209 / Linhao cgs6 / production bsg columns / (a) / (b) / Athena++ t=0,
# and a table at the wall (20 Rsun), Fe bump (max kappa_R 30-46 Rsun), anchor (tau_R 3), photosphere (tau 2/3), top.
# kappa = deck kappa_R table (z0.008) on each profile's (T, rho); tau integrated from each profile's own top.
import sys, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, '/scratch/jma/atmos/icC/tree/tools/ic_star')
from icstd import mesa as MS, micro as MI
W = '/scratch/jma/bsgic'; RS = MS.RSUN_MESA; KB, MU_, A, C = 1.380649e-16, 1.66054e-24, MI.A_RAD_, MI.CL
ROSS = '/scratch/jma/auditfm/in/fp/bsg/rosseland_mesakap_gs98_x0.70_z0.008.txt'
st = MI.Star(1.0, 1.0, 1.0, W + '/eos_ideal_mu0.615.txt', ROSS, -21, 2.0, 0.0, 1e-4, 1e-3, verbose=False)
P = {}
me = MS.read('/scratch/jma/profile209.data', 'mesa')
nm = open('/scratch/jma/profile209.data').read().splitlines()[5].split()
d = np.loadtxt('/scratch/jma/profile209.data', skiprows=6); cl = {k: d[:, i] for i, k in enumerate(nm)}
o = np.argsort(cl['logR'])
k = me['rc'] > 15*RS
P['profile209 (MESA zone centres)'] = dict(r=me['rc'][k], T=me['T'][k], rho=me['rho'][k], P=me['P'][k],
    lrad=np.interp(me['rc'][k], 10**cl['logR'][o]*RS, 10**cl['log_Lrad'][o]/cl['luminosity'][o]), mu=None, kM=me['kap'][k])
def col7(f, mu, L, lab):
    x = np.loadtxt(f); r, rho, F, T = x[:, 0], x[:, 1], x[:, 3], x[:, 5]
    P[lab] = dict(r=r, T=T, rho=rho, P=rho*KB*T/(mu*MU_) + A*T**4/3, lrad=4*np.pi*r**2*F/L, mu=mu)
x = np.loadtxt('/scratch/jma/atmos/icC/bsg_mesa_clean.txt'); x = x[(x[:, 0] > 15*RS) & (x[:, 0] < 48.33*RS)]   # (its 52.49 Rsun top row follows a 4.2 Rsun gap: dropped)
P['Linhao cgs6 (MESA_profile_combined)'] = dict(r=x[:, 0], T=x[:, 1], rho=x[:, 2], P=x[:, 2]*KB*x[:, 1]/(0.62*MU_) + A*x[:, 1]**4/3,
    lrad=4*np.pi*x[:, 0]**2*x[:, 5]/5.581461e38, mu=0.62)
col7('/scratch/jma/atmos/icC/ic_bsgC3.txt', 0.62, 5.581461e38, 'production bsgC3 (C)')
x = np.loadtxt('/scratch/jma/auditfm/in/fp/bsg/ic_ma2026_f0.txt')
P['production R (ic_ma2026_f0)'] = dict(r=x[:, 0], T=x[:, 5], rho=x[:, 1], P=x[:, 1]*KB*x[:, 5]/(0.62*MU_) + A*x[:, 5]**4/3,
    lrad=4*np.pi*x[:, 0]**2*x[:, 3]/5.581461e38, mu=0.62)
L209 = 5.54471551e38
col7(W + '/out/bsg209C/ic_bsg209C.txt', 0.615, L209, '(a) bsg209C convective')
col7(W + '/out/bsg209R/ic_bsg209R.txt', 0.615, L209, '(b) bsg209R radiative')
x = np.loadtxt(W + '/athpp_prof_0.txt'); r = x[:, 0]*RS; kk = st.kap(x[:, 4], x[:, 1])
lr = -C/(3*kk*x[:, 1])*np.gradient(x[:, 3], r)*4*np.pi*r**2/5.581461e38
P['Athena++ prod_seeded t=0 (shell mean)'] = dict(r=r, T=x[:, 4], rho=x[:, 1], P=x[:, 2] + x[:, 3]/3, lrad=lr, mu=0.62)
out = open(W + '/compare209_table.txt', 'w')
def pr(s): print(s); out.write(s + '\n')
pr('# BSGIC compare209: kappa = deck kappa_R (%s) on each profile; tau_R from each profile\'s own top; P = P_gas(ideal mu) + aT^4/3'
   ' (MESA: its logP); L_rad/L: column F_r (C/R files), MESA log_Lrad/L, Athena++ diffusion of its Er' % ROSS.split('/')[-1])
pr('# %-38s %-9s %9s %10s %10s %10s %7s %7s' % ('profile', 'point', 'r/Rsun', 'T[K]', 'rho[g/cc]', 'P[cgs]', 'kappa', 'Lrad/L'))
for lab, q in P.items():
    r = q['r']; q['k'] = st.kap(q['T'], q['rho'])
    a = q['k']*q['rho']; tau = np.concatenate([np.cumsum((0.5*(a[1:] + a[:-1])*np.diff(r))[::-1])[::-1], [0.0]])
    q['tau'] = tau
    def at(x, nm_):
        i = int(np.argmin(abs(r - x)))
        pr('  %-38s %-9s %9.4f %10.4e %10.4e %10.4e %7.4f %7.4f' % (lab[:38], nm_, r[i]/RS, q['T'][i], q['rho'][i], q['P'][i], q['k'][i], q['lrad'][i]))
    at(20*RS, 'wall')
    b = (r > 30*RS) & (r < 46*RS); at(r[b][np.argmax(q['k'][b])], 'Fe bump')
    for t_, nm_ in ((3.0, 'anchor'), (2.0/3.0, 'photosph')):
        j = np.where(tau >= t_)[0]
        if j.size: at(r[j[-1]], nm_ + ('' if r[-1] > 49*RS else '*'))
    at(r[-1], 'top')
    if lab.startswith('('): pr('  %-38s max fmlt %.4f' % (lab[:38], 0.0 if 'lrad' not in q else float(np.max(1 - q['lrad'][q['r'] < 48*RS]))))
pr('# * profile ends below 49 Rsun: tau from its own top, not a photosphere (MESA: its tau column photosphere_r 50.5657)')
fig, ax = plt.subplots(1, 2, figsize=(13, 5))
for lab, q in P.items():
    ls = '-' if lab.startswith('(') else ('--' if 'production' in lab else ':')
    lw = 2 if lab.startswith('(') else 1.2
    kw = dict(lw=lw, label=lab)
    if lab.startswith('profile209'): ls, kw = 'o', dict(ms=2.5, color='k', label=lab, zorder=5)
    if lab.startswith('Linhao'): kw = dict(lw=2.5, color='orange', label=lab, zorder=4)
    ax[0].semilogy(q['r'], q['T'], ls, **kw); ax[1].semilogy(q['r'], q['rho'], ls, **kw)
for a_, yl in zip(ax, ('T [K]', r'$\rho$ [g/cm$^3$]')):
    a_.set_xlabel('r [cm]'); a_.set_ylabel(yl); a_.set_xlim(1.3e12, 5.6e12); a_.grid(alpha=.3)
ax[0].set_ylim(5e3, 2e6); ax[1].set_ylim(1e-17, 2e-4); ax[1].legend(fontsize=7)
fig.suptitle('BSG profile209 (L. Ma model 209): MESA vs Linhao cgs6 vs production vs new ICs (a) convective, (b) radiative')
fig.tight_layout(); fig.savefig(W + '/compare209.png', dpi=130)
