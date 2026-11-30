"""strip1.py: NOTE 30i (USER: tau_R = 1). docfig.py strip() on the same final dumps, with the ph23 sampling moved to tau_R = 1
(p1.py = p23.py with only the depth changed) for BOTH rows: v_r and T_eff (comoving-flux T_eff at each column's own tau_R = 1, for all stars;
at 2/3 the non-bsg T_eff row came from the page red files, which p23 reproduced). Limits re-derived by docfig.lims on the last dump (same
percentiles; TEFIX t9 limits stay fixed, USER 11-25). Output as strip400.py: PNG at 400 dpi + PDF (rasterized maps, pdf.fonttype 42)."""
import sys, os, re, numpy as np
sys.path.insert(0, '/resnick/groups/carnegie_poc/jingze/docfig_1125'); import docfig
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
plt.rcParams.update({'savefig.dpi': 400, 'pdf.fonttype': 42, 'ps.fonttype': 42})
O = docfig.O; OUT = O + 'out400/'
def ph1(s, f, d):
    n = re.search(r'red_(\d+)', f).group(1); z = np.load(O + 'p1/%s_%05d.npz' % (s, int(n))); assert abs(float(z['t']) - d['t']) < 1e-3, (s, n, float(z['t']), d['t'])
    d['vr'] = z['v'].T.astype(float); d['nnone'] = int(z['nnone']); d['rph23'] = float(np.nanmedian(z['r'])) / docfig.RS; d['te'] = z['te'].T.astype(float); return d
docfig.ph23 = ph1
def strip():
    S = ['bsg', 'm35mms', 'm35zams', 't9l62', 't9mlt']; N = dict(bsg='M20 BSG', m35mms='M35 MMS', m35zams='M35 ZAMS', t9l62='M56 LBV (radiative IC)', t9mlt='M56 LBV')
    fig, ax = plt.subplots(2, 5, figsize=(15, 6.4)); fig.subplots_adjust(left=0.045, right=0.985, top=0.95, bottom=0.10, wspace=0.34, hspace=0.34)
    for j, s in enumerate(S):
        F = docfig.files(s); d = docfig.load(s, F[-1]); L = docfig.lims(s, [len(F) - 1])
        print('LIMS %s %s t %.3f d: v_r +-%.2f km/s, T_eff %.0f-%.0f K%s; NaN columns %d' % (s, os.path.basename(F[-1]), d['t'], L['v'], L['te'][0], L['te'][1], ' (TEFIX)' if s in docfig.TEFIX else '', d['nnone']), flush=True)
        for i, (f, cm, lo, hi, lab) in enumerate(((d['vr'], docfig.FUS, -L['v'], L['v'], r'$\rm v_r(\tau_R=1)\ [km\ s^{-1}]$'), (d['te'] / 1e3, docfig.ICE, L['te'][0] / 1e3, L['te'][1] / 1e3, r'$\rm T_{eff}\ [10^3\ K]$'))):
            a = ax[i, j]; pc = a.pcolormesh(d['x1'], d['x2'], np.ma.masked_invalid(f), cmap=docfig.cm_(cm), vmin=lo, vmax=hi, shading='flat', rasterized=True); a.set_box_aspect(0.5 if s.startswith('t9') else 1.0); a.xaxis.set_major_locator(MaxNLocator(3)); a.yaxis.set_major_locator(MaxNLocator(3)); a.tick_params(labelsize=9); a.set_xlabel(r'$\rm \phi\ [deg]$', fontsize=10, labelpad=1); a.set_ylabel(r'$\rm latitude\ [deg]$', fontsize=10, labelpad=1)
            docfig.sbar(a, s, d); cb = fig.colorbar(pc, ax=a, orientation='horizontal', pad=0.24, shrink=0.9, extend='both'); cb.locator = MaxNLocator(3); cb.update_ticks(); cb.ax.tick_params(labelsize=9); cb.set_label(lab, fontsize=10)
            if i == 0: a.set_title('%s, t = %.1f d' % (N[s], d['t']), fontsize=11)
    fig.savefig(OUT + 'doc_strip_400dpi_tau1.png', dpi=400); fig.savefig(OUT + 'doc_strip_tau1.pdf', dpi=400, format='pdf'); plt.close(fig); print('strip written', OUT)
if __name__ == '__main__': strip()
