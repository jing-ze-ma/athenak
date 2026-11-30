"""s23.py: NOTE 11-30c per-cell T statistics for the Schultz+2023 comparison (read only). m35mms (3 29h dumps) and m35zams
(last dump). Data path, grid and tau_R method of hrd3d_1129/w3dh.py tph() (w3d.assemble, x1grid faces, the run's Rosseland
table via render3d.kappa, bilinear in log T / log rho, clamped as the code)."""
import os, sys, glob, re, numpy as np
sys.path.insert(0, '/resnick/groups/carnegie_poc/jingze/mov3d_1125'); import w3d
r3 = w3d.r3; OUT = os.path.dirname(os.path.abspath(__file__)) + '/'
J = '/resnick/groups/carnegie_poc/jingze/'
JOBS = [('m35mms', 432), ('m35mms', 456), ('m35mms', 480), ('m35zams', 480)]
if sys.argv[1:]: JOBS = [(a.split(':')[0], int(a.split(':')[1])) for a in sys.argv[1:]]   # 30g: jobs from the command line (method unchanged)
def deck(d, k):
    m = re.search(r'^\s*%s\s*=\s*([^\s#]+)' % k, open(d + 'deck.athinput').read(), re.M); return m[1]
def wpct(T, w, qs):  # weighted percentiles per shell: T (ncol, nr), w (ncol,)
    o = np.argsort(T, axis=0); Ts = np.take_along_axis(T, o, 0); cw = np.cumsum(w[o], 0); cw = (cw - 0.5*w[o])/w.sum()
    return np.array([[np.interp(q, cw[:, i], Ts[:, i]) for i in range(T.shape[1])] for q in qs])
def cross(tauf, kr, rf, lev):  # w3dh.tph: outermost cell whose inner-face tau >= lev, exact crossing inside it
    nr = kr.shape[2]; ge = tauf[..., :nr] >= lev; i = nr-1-np.argmax(ge[..., ::-1], -1)
    ta = np.take_along_axis(tauf, (i+1)[..., None], -1)[..., 0]; k = np.take_along_axis(kr, i[..., None], -1)[..., 0]
    return np.where(ge[..., 0], rf[i+1]-(lev-ta)/np.maximum(k, 1e-300), rf[0]), i, ge[..., 0]
def logTat(rph, rc, lT):
    nr = len(rc); ic = np.clip(np.searchsorted(rc, rph)-1, 0, nr-2); w = np.clip((rph-rc[ic])/(rc[ic+1]-rc[ic]), 0, 1)
    return np.exp((1-w)*np.take_along_axis(lT, ic[..., None], -1)[..., 0] + w*np.take_along_axis(lT, (ic+1)[..., None], -1)[..., 0])
S = []
for s, n in JOBS:
    c = w3d.RUNS[s]; d = J + 'prod_c1_1124/%s/' % s; mu, gam, tabf = float(deck(d, 'mu')), float(deck(d, 'gamma')), deck(d, 'he_opac_table')
    assert os.path.realpath(tabf) == os.path.realpath(c['table']), (tabf, c['table'])
    tab = r3.read_ross(tabf); a = w3d.bc.read_binary(c['hydro'] % n); t, cyc = float(a['time']), int(a['cycle']); dty = str(np.asarray(a['mb_data']['dens'][0]).dtype)
    A, rf, thf, phf = w3d.assemble(a, ['dens', 'eint']); x1v = np.array(a['mb_x1v'][0], float); del a
    gr = np.array([x.split()[:4] for x in open(c['grid']) if not x.startswith('#') and len(x.split()) == 4], float); nr = A['dens'].shape[2]; rff = gr[3:3+nr+1, 1]
    if len(rff) == nr + 1: rf = rff
    rho = A['dens']; T = (gam-1)*mu*r3.MU_K*A['eint']/rho; del A
    kap = r3.kappa(tab, rho, T); kr = kap*rho; nph, nth, _ = rho.shape
    th = 0.5*(thf[1:]+thf[:-1]); ph = 0.5*(phf[1:]+phf[:-1]); w2 = np.broadcast_to(np.sin(th)[None, :], (nph, nth)); wf = w2.ravel()
    sh = lambda X: (X*w2[..., None]).sum((0, 1))/w2.sum()
    P = wpct(T.reshape(-1, nr), wf, (0.025, 0.5, 0.975)); TV = sh(T); km = sh(kap); krm = sh(kr)
    dr = np.diff(rf); rc = r3.centroid(rf[:-1], rf[1:]); tauf = np.zeros((nph, nth, nr+1)); tauf[..., :nr] = np.flip(np.cumsum(np.flip(kr*dr, 2), 2), 2)
    lT = np.log(T); r23, i23, ok23 = cross(tauf, kr, rf, 2/3.); r1, i1, ok1 = cross(tauf, kr, rf, 1.0)
    T23 = logTat(r23, rc, lT); T1 = logTat(r1, rc, lT); k23 = np.take_along_axis(kap, i23[..., None], -1)[..., 0]; rho23 = np.take_along_axis(rho, i23[..., None], -1)[..., 0]
    chk = ''
    f0 = '/resnick/groups/carnegie_poc/jingze/hrd3d_1129/tph_%s_%05d.npy' % (s, n)
    if os.path.exists(f0): chk = '; check vs hrd3d_1129 tph cache: max |T_23/T_tph - 1| = %.2e' % np.abs(T23/np.load(f0) - 1).max()
    base = OUT + '%s_%05d' % (s, n)
    H = ['%s %s: hydro_w %s, t %.6e s, cycle %d, dtype %s (promoted to float64); grid nph %d nth %d nr %d (active cells)' % (s, c['title'], os.path.basename(c['hydro'] % n), t, cyc, dty, nph, nth, nr),
         'gas T = (gamma-1) mu m_u eint/(k_B rho), gamma %s mu %s; kappa_R [cm^2/g] from %s (includes electron scattering; bilinear in log T, log rho, clamped to the table box = the code)' % (gam, mu, tabf),
         'shell stats: sin(theta)-weighted over the (theta, phi) cells of each radial cell; percentiles from the weighted CDF (midpoint rule, linear between sorted cells); T_V = <T> (as 29h); kappa_mean = <kappa_R>; kapparho_mean = <kappa_R rho> [1/cm]']
    np.savetxt(base + '_shell.txt', np.column_stack([x1v, P[0], P[1], P[2], TV, km, krm]), fmt='%.10e', header='\n'.join(H + ['columns: r T_p2.5 T_p50 T_p97.5 T_V kappa_mean kapparho_mean']))
    Hc = H[:2] + ['per column (theta, phi cell centres, rad): tau_R integrated inward from the outer face of the last active cell (tau = 0 there) as sum kappa_R rho dr (x1grid faces);',
                  'r_23, r_1: exact crossing inside the outermost cell whose inner-face tau >= 2/3 (resp. 1); T_23, T_1: log T linear in r between the bracketing cell centroids (hrd3d_1129 w3dh.py tph method);',
                  'kappa_23 = kappa_R [cm^2/g] of the cell holding the 2/3 crossing, rho_23 its density; columns that never reach tau 2/3 (1): r = inner face (counts %d, %d)' % ((~ok23).sum(), (~ok1).sum()) + chk,
                  'columns: theta phi r_23 T_23 r_1 T_1 kappa_23 rho_23']
    TH, PH = np.meshgrid(th, ph)
    np.savetxt(base + '_columns.txt', np.column_stack([q.ravel() for q in (TH, PH, r23, T23, r1, T1, k23, rho23)]), fmt='%.10e', header='\n'.join(Hc))
    np.savez_compressed(base + '.npz', r=x1v, T_p2p5=P[0], T_p50=P[1], T_p97p5=P[2], T_V=TV, kappa_mean=km, kapparho_mean=krm, theta=th, phi=ph,
                        r_23=r23, T_23=T23, r_1=r1, T_1=T1, kappa_23=k23, rho_23=rho23, time=t, cycle=cyc, header='\n'.join(H + Hc[2:4]), note='2-D arrays are (phi, theta)')
    S.append('%s_%05d: t %.6e cycle %d dtype %s; median r_23 %.5e T_23 %.1f r_1 %.5e T_1 %.1f; no-crossing columns %d/%d%s' % (s, n, t, cyc, dty, np.median(r23), np.median(T23), np.median(r1), np.median(T1), (~ok23).sum(), (~ok1).sum(), chk)); print(S[-1], flush=True)
open(OUT + ('S23_SUMMARY.txt' if not sys.argv[1:] else 'S23_SUMMARY_%s.txt' % '_'.join(a.replace(':', '') for a in sys.argv[1:])), 'w').write('\n'.join(S) + '\n'); print('DONE', flush=True)
