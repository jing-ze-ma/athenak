"""an2.py: HLLRES2 readings (27zzs items 1-4) + F1-F3 into argv[1]. Arms W1H W1L W1L0 W1E2 (spec in hllres2_1127/spec), references W1 W1E (27za, hllres_1127/spec). Read only."""
import sys, glob, os, re, numpy as np
sys.path.insert(0, '/resnick/groups/carnegie_poc/jingze/wt_bsgnote1101/docs/handover/plot_style'); import idort_style; idort_style.use()
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
RP = 9.554e11; J = '/resnick/groups/carnegie_poc/jingze/'; OUT = sys.argv[1]; os.makedirs(OUT, exist_ok=True)
ARMS = ['W1H', 'W1L', 'W1L0', 'W1E2']; REF = ['W1', 'W1E']
SD = {a: J + 'hllres2_1127/spec/' + a + '/' for a in ARMS}; SD.update({a: J + 'hllres_1127/spec/' + a + '/' for a in REF})
HD = {a: J + 'hllres2_1127/' + a + '/' for a in ARMS}; HD.update({a: J + 'hllres_1127/' + a + '/' for a in REF})
COL = {'W1H': 'r', 'W1L': 'b', 'W1L0': 'C2', 'W1E2': 'C4', 'W1': 'k', 'W1E': '0.5'}
LAB = {'W1H': 'W1H hllc', 'W1L': 'W1L lhllc, sensor 1', 'W1L0': 'W1L0 lhllc, sensor 0', 'W1E2': 'W1E2 hlle', 'W1': 'W1 hllc (rel6, 27za)', 'W1E': 'W1E hlle (rel6, 27za)'}
def load(a): Z = [dict(np.load(f)) for f in sorted(glob.glob(SD[a] + 's_*.npz'))]; Z.sort(key=lambda d: float(d['t'])); return Z
def k20(z): return np.arange(z['sp'].shape[0])*20.0/float(z['wdeg'])
def cpw(z, kk): return z['N'][0]*20.0/float(z['wdeg'])/kk
def near(Z, t): return min(Z, key=lambda z: abs(float(z['t']) - t))
def ir(z, x): return int(np.argmin(abs(z['r']/RP - x)))
def band(z, i, lo=20, hi=32): k = k20(z); m = (k >= lo) & (k <= hi); return np.sqrt(z['sp'][m, i].sum())/1e5
def peak(z, i): k = k20(z); m = (k >= 6) & (k <= 60); p = z['sp'][:, i]*m; j = int(np.argmax(p)); w = z['sp'][m, i]; return k[j], (w*k[m]).sum()/w.sum()
def axis(z, i, lo=20, hi=32): k = k20(z); m = (k >= lo) & (k <= hi); return z['sa'][m, i].sum()/max(z['sp'][m, i].sum(), 1e-99), z['cax'][m].sum()/max(z['cnt'][m].sum(), 1)
D = {a: load(a) for a in ARMS + REF}
def efold(T, y, u, v):
    q = (T >= u) & (T <= v) & (y > 0)
    if q.sum() < 4: return 'n/a'
    p = np.polyfit(T[q], np.log(y[q]), 1); res = np.log(y[q]) - np.polyval(p, T[q]); return '%.2e s (ln-res rms %.2f)' % (1/p[0], res.std())
print('## Items 1-2 (band = the W1 band window k20 20-32; v_r - shell mean; k20 = k per 20 deg; cpw = lateral cells per wavelength)')
B26 = {}; EF = {}
for a, Z in D.items():
    T = np.array([float(z['t']) for z in Z]); print('\n### %s: %d dumps, t %.3e - %.3e' % (a, len(Z), T[0], T[-1]))
    for x in (0.72, 0.74, 0.76):
        y = np.array([band(z, ir(z, x)) for z in Z]); rows = []
        for tt in np.arange(1e4, min(T[-1], 3.5e5) + 1, 1e4):
            j = int(np.argmin(abs(T - tt)))
            if abs(T[j] - tt) < 901: rows.append('%.2g %.2e' % (tt, y[j]))
        print('- r %.2f band rms [km/s] every 1e4 s: %s' % (x, '; '.join(rows)))
        g = [efold(T, y, u, v) for u, v in ((1e5, 2e5), (2e5, 2.6e5), (2.6e5, 3.5e5))]; EF[(a, x)] = g
        print('  - e-fold 1-2e5: %s | 2-2.6e5: %s | 2.6-3.5e5: %s' % tuple(g))
        for tt in (1.8e5, 2.6e5, 3.46e5):
            z = near(Z, tt); i = ir(z, x); pk, pw = peak(z, i); s, c = axis(z, i)
            if x == 0.74 and tt == 2.6e5: B26[a] = band(z, i)
            print('  - t %.3e: peak k20 %.1f (cpw %.1f), power-weighted k20 %.1f (cpw %.1f); band (20-32) rms %.3e km/s, axis share %.2f (counting share %.3f)' % (float(z['t']), pk, cpw(z, pk), pw, cpw(z, pw), band(z, i), s, c))
print('\n## Item 1b: the W1 band window k20 20-32 at 0.74 R_ph,IC, t = 2.6e5 s (ratio to W1H)')
for a in ARMS + REF: print('- %s: %.3e km/s (%.3g x W1H)' % (a, B26[a], B26[a]/B26['W1H']))
print('\n## Item 3: side effects against W1H over 2-3.5e5 s (hst means; KE per unit solid angle, 1e39 erg/sr)')
OMn = 0.17453293*(np.cos(np.radians(85)) - np.cos(np.radians(95)))
def hst(a):
    f = glob.glob(HD[a] + '*.user.hst')[0]; n = re.findall(r'\[\d+\]=(\S+)', open(f).readlines()[1]); x = np.loadtxt(f, ndmin=2); return dict(zip(n, x.T))
def scyc(a):
    L = open(HD[a] + 'log.0', errors='replace').read(); e = [(int(m[2]), float(m[1])) for m in re.finditer(r'^elapsed=(\S+) cycle=(\d+)', L, re.M)]
    if len(e) < 3: return float('nan')
    c, w = np.array(e).T; q = c >= c[-1]*0.5; return (w[q][-1] - w[q][0])/max(c[q][-1] - c[q][0], 1)
R = {}
for a in ARMS + REF:
    H = hst(a); t = H['time']; q = (t >= 2e5) & (t <= 3.5e5); ql = (t >= t[-1] - 2e4)
    Z = [z for z in D[a] if 2e5 <= float(z['t']) <= 3.5e5]; vr = {}
    for x in (0.90, 0.95, 1.00):
        if Z and 'rms_all' in Z[0]: vr[x] = np.mean([z['rms_all'][int(np.argmin(abs(z['r_all']/RP - x)))] for z in Z])/1e5
        else: vr[x] = float('nan')
    R[a] = dict(KE=H['KE_int'][q].mean()/OMn/1e39, KEr=H['KEr_int'][q].mean()/OMn/1e39, Lt=H['L_top'][q].mean(), LtLi=(H['L_top'][q]/H['L_in'][q]).mean(), Md=H['Mdot_top'][q].mean(), Mdl=H['Mdot_top'][ql].mean(), dt=np.median(H['dt'][q]), sc=scyc(a), **{'v%.2f' % x: vr[x] for x in vr})
w = R['W1H']
for a in ARMS + REF:
    r = R[a]; print('- %s: KE_int %.4f (%.3f x W1H), KEr_int %.4f (%.3f x), L_top %.4e (%.4f x), L_top/L_in %.4f, Mdot_top mean %.3e (%.3g x W1H), last 2e4 s %.3e (%.3g x); rms v_r - mean [km/s] 0.90 %.4f / 0.95 %.4f / 1.00 %.4f (%.3f / %.3f / %.3f x); dt median %.4g s; s/cycle (second half) %.3f' % (a, r['KE'], r['KE']/w['KE'], r['KEr'], r['KEr']/w['KEr'], r['Lt'], r['Lt']/w['Lt'], r['LtLi'], r['Md'], r['Md']/w['Md'] if w['Md'] else np.nan, r['Mdl'], r['Mdl']/w['Mdl'] if w['Mdl'] else np.nan, r['v0.90'], r['v0.95'], r['v1.00'], r['v0.90']/w['v0.90'], r['v0.95']/w['v0.95'], r['v1.00']/w['v1.00'], r['dt'], r['sc']))
print('\n## Item 4: W1H (41bbe91d6) against W1 (rel6, 27za), band k20 20-32 at 0.74')
for tt in (1.8e5, 2.6e5, 3.46e5): print('- t %.3g: W1H %.3e, W1 %.3e km/s (ratio %.3g)' % (tt, band(near(D['W1H'], tt), ir(D['W1H'][0], 0.74)), band(near(D['W1'], tt), ir(D['W1'][0], 0.74)), band(near(D['W1H'], tt), ir(D['W1H'][0], 0.74))/band(near(D['W1'], tt), ir(D['W1'][0], 0.74))))
print('- e-fold at 0.74 (1-2e5 | 2-2.6e5 | 2.6-3.5e5): W1H %s; W1 %s' % (' | '.join(EF[('W1H', 0.74)]), ' | '.join(EF[('W1', 0.74)])))
# F1
fig, ax = plt.subplots(figsize=(10, 7))
for a, Z in D.items():
    T = np.array([float(z['t']) for z in Z]); ax.semilogy(T/1e5, [band(z, ir(z, 0.74)) for z in Z], color=COL[a], ls='--' if a in REF else '-', label=LAB[a])
ax.set_xlabel(r'$\rm t\ [10^5\ s]$'); ax.set_ylabel(r'$\rm band\ (k_{20}\ 20-32)\ rms\ v_r\ at\ 0.74\ R_{ph}\ [km/s]$'); ax.legend(fontsize=12); fig.savefig(OUT + 'F1_band_rms_074.png', dpi=150, bbox_inches='tight'); plt.close(fig)
# F2
fig, axs = plt.subplots(1, 2, figsize=(14, 7), sharey=True)
for ax, tt in zip(axs, (2.6e5, 3.46e5)):
    for a, Z in D.items():
        z = near(Z, tt); i = ir(z, 0.74); k = k20(z); ax.loglog(k[1:], np.sqrt(z['sp'][1:, i])/1e5, color=COL[a], ls='--' if a in REF else '-', label=LAB[a])
    ax.axvspan(20, 32, color='0.9', zorder=0); ax.set_xlabel(r'$\rm k_{20}\ (per\ 20\ deg)$'); ax.set_title(r'$\rm t = %.2f \times 10^5\ s$' % (tt/1e5), fontsize=16); ax.set_xlim(2, 200)
axs[0].set_ylabel(r'$\rm amplitude\ per\ |k|\ bin\ [km/s]$'); axs[0].legend(fontsize=11); fig.savefig(OUT + 'F2_spectrum_074.png', dpi=150, bbox_inches='tight'); plt.close(fig)
# F3
fig, axs = plt.subplots(1, 2, figsize=(14, 7))
for a in ARMS:
    H = hst(a); axs[0].plot(H['time']/1e5, H['KE_int']/OMn/1e39, color=COL[a], label=LAB[a]); axs[1].semilogy(H['time']/1e5, np.abs(H['Mdot_top']), color=COL[a])
axs[0].set_xlabel(r'$\rm t\ [10^5\ s]$'); axs[1].set_xlabel(r'$\rm t\ [10^5\ s]$'); axs[0].set_ylabel(r'$\rm KE_{int}\ [10^{39}\ erg/sr]$'); axs[1].set_ylabel(r'$\rm |\dot M_{top}|\ [g/s]$'); axs[0].legend(fontsize=12)
fig.savefig(OUT + 'F3_KE_Mdot.png', dpi=150, bbox_inches='tight'); plt.close(fig)
print('\nfigures: ' + ' '.join(sorted(os.path.basename(f) for f in glob.glob(OUT + 'F*.png'))))
