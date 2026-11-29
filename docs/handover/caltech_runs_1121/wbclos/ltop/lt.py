"""lt.py: NOTE 11-30b L_top / L_in from the production user.hst at the 29h and 30a dump times (read only), plus the
29h-style profiles (wb.py columns) of the 10 m35zams dumps used in 30a."""
import os, re, sys, glob, shutil, numpy as np
sys.path.insert(0, '/resnick/groups/carnegie_poc/jingze/rsgE_page/vispy_4de8168d'); import bin_convert as bc
J = '/resnick/groups/carnegie_poc/jingze/'; W = J + 'wt_bsgnote1101/docs/handover/caltech_runs_1121/wbclos/'; OUT = W + 'ltop/'
RUNS = [('bsg', J + 'prod_c1_1124/bsg/', 'bsg3d', 1.503e6), ('m35mms', J + 'prod_c1_1124/m35mms/', 'm35mms', 5.711e4),
        ('m35zams', J + 'prod_c1_1124/m35zams/', 'm35zams', None), ('t9l62', J + 'prod_c4_1124/t9l62/', 't9l62', 2.434e6),
        ('t9mlt', J + 'prod_mlt_1125/t9mlt/', 't9l62', 5.154e5)]
MU_K = 1.66053906660e-24/1.380649e-16
def deck(d, k):
    m = re.search(r'^\s*%s\s*=\s*([^\s#]+)' % k, open(d + 'deck.athinput').read(), re.M); return m[1] if m else None
def hdr(f):
    t = open(f, 'rb').read(400).decode('latin1'); return float(re.search(r'time=(\S+)', t)[1]), int(re.search(r'cycle=(\d+)', t)[1])
def assemble(h, v):
    lg = np.asarray(h['mb_logical']); n3, n2, n1 = np.asarray(h['mb_data'][v][0]).shape
    N3, N2, N1 = n3*(lg[:, 2].max() + 1), n2*(lg[:, 1].max() + 1), n1*(lg[:, 0].max() + 1); A = np.empty((N3, N2, N1)); X2 = np.empty(N2); X1 = np.empty(N1)
    for m in range(len(lg)):
        A[lg[m, 2]*n3:(lg[m, 2] + 1)*n3, lg[m, 1]*n2:(lg[m, 1] + 1)*n2, lg[m, 0]*n1:(lg[m, 0] + 1)*n1] = np.asarray(h['mb_data'][v][m], float)
        X2[lg[m, 1]*n2:(lg[m, 1] + 1)*n2] = np.asarray(h['mb_x2v'][m]); X1[lg[m, 0]*n1:(lg[m, 0] + 1)*n1] = np.asarray(h['mb_x1v'][m])
    return A, X1, X2
def shell(A, w): return (A*w[None, :, None]).sum(axis=(0, 1))/(w.sum()*A.shape[0])
def readhst(f):
    lab = None
    for line in open(f):
        if line.startswith('#') and '[1]=' in line: lab = re.findall(r'\[\d+\]=(\S+)', line)
    a = np.loadtxt(f, comments='#'); t = a[:, 0]
    # restarts: a later row with time <= an earlier one supersedes the earlier rows from that time on
    order = []; 
    for i in range(len(t)):
        while order and t[order[-1]] >= t[i]: order.pop()
        order.append(i)
    return lab, a[order], len(t) - len(order)
S = []
for tag, d, pre, tt in RUNS:
    x2a, x2b, x3a, x3b = (float(deck(d, k)) for k in ('x2min', 'x2max', 'x3min', 'x3max'))
    Om = (np.cos(x2a) - np.cos(x2b))*(x3b - x3a); fs = 4*np.pi/Om
    hf = glob.glob(d + '*.user.hst')[0]; lab, a, ndrop = readhst(hf); iT, iL, iI = 0, lab.index('L_top'), lab.index('L_in')
    t = a[:, iT]; Lt = a[:, iL]; Li = a[:, iI]
    cf = np.load(W + 'convflux/%s_convflux.npz' % tag); t30 = np.asarray(cf['t_dumps'])
    t29 = [float(x) for x in re.findall(r'%s_t(\S+?)\.txt' % tag, open(W + 'SUMMARY.txt').read())]
    hw = sorted(glob.glob(d + 'bin/%s.hydro_w.*.bin' % pre))
    if tt is None:  # m35zams: turnover from its last dump, wb.py method
        h = bc.read_binary(hw[-1]); vr, X1, X2 = assemble(h, 'velx'); w = np.sin(X2); vm = shell(vr, w); vrms = np.sqrt(np.maximum(shell(vr**2, w) - vm**2, 0))
        sel = (vrms > 0.2*vrms.max()) & (X1 < 0.98*X1.max()); tt = (np.gradient(X1)[sel]/np.maximum(vrms[sel], 1e-30)).sum(); ttsrc = 'estimated here from the last dump (wb.py method, %d cells)' % sel.sum()
    else: ttsrc = 'from ../SUMMARY.txt'
    rows = []
    for kind, ts in (('29h', t29), ('30a', t30)):
        for x in ts:
            j = int(np.argmin(abs(t - x))); rows.append('%s dump t %.6e | hst row t %.6e (dt %+.2e s): L_top %.6e  L_in %.6e  (full sphere x4pi/Omega: L_top %.6e  L_in %.6e) erg/s' % (kind, x, t[j], t[j] - x, Lt[j], Li[j], Lt[j]*fs, Li[j]*fs))
    sel = t >= t[-1] - tt
    H = ['%s: L_top, L_in from %s (columns [%d]=L_top, [%d]=L_in; %d superseded rows after restarts dropped)' % (tag, hf, iL + 1, iI + 1, ndrop),
         'definition (src/pgen/he_star_vet.cpp HeStarHist, same in all 3 production binaries): wedge sums over the x1 faces, F * area1 (area1 = r^2 dOmega);',
         '  L_top = outer face of the last active cell (clean staggered: CleanBndAcc energy through the top face / dt), L_in = inner face of the first active cell (same, bottom); erg/s, WEDGE only',
         'wedge: theta %.6f-%.6f, phi %.6f-%.6f, Omega = %.6e sr; full sphere = wedge x 4pi/Omega = x %.6f' % (x2a, x2b, x3a, x3b, Om, fs),
         'window: last turnover t %.6e-%.6e s (turnover %.3e s, %s), %d rows' % (t[sel][0], t[-1], tt, ttsrc, sel.sum()), 'columns: time L_top L_in (wedge, erg/s)']
    np.savetxt(OUT + '%s_ltop_lastturnover.txt' % tag, np.column_stack([t[sel], Lt[sel], Li[sel]]), fmt='%.10e', header='\n'.join(H))
    S += ['== %s' % tag] + H[:5] + rows + ['last-turnover mean (wedge): L_top %.6e  L_in %.6e ; full sphere L_top %.6e  L_in %.6e' % (Lt[sel].mean(), Li[sel].mean(), Lt[sel].mean()*fs, Li[sel].mean()*fs)]
    print(S[-1], flush=True)
    if tag == 'm35zams':  # 29h-style per-dump profiles of the 10 30a dumps (wb.py code)
        mu, gam = float(deck(d, 'mu')), float(deck(d, 'gamma')); ic = deck(d, 'he_ic_file')
        T = np.array([hdr(f)[0] for f in hw]); vt = sorted(glob.glob(d + 'bin/%s.vet.*.bin' % pre)); TV = np.array([hdr(f)[0] for f in vt])
        vv = sorted(glob.glob(d + 'bin/%s.vet_vet.*.bin' % pre)); TVV = np.array([hdr(f)[0] for f in vv])
        raw = open(hw[-1], 'rb').read(3000000); i = raw.find(b'<par_end>'); open(OUT + 'm35zams_PAR_DUMP.txt', 'w').write(raw[:i].decode('latin1') if i > 0 else '')
        shutil.copy(glob.glob(d + '*.x1grid.txt')[0], OUT + 'm35zams_x1grid.txt')
        for x in t30:
            j = int(np.argmin(abs(T - x))); h = bc.read_binary(hw[j]); tj, cyc = float(h['time']), int(h['cycle']); dt_ = str(np.asarray(h['mb_data']['dens'][0]).dtype)
            rho, X1, X2 = assemble(h, 'dens'); w = np.sin(X2); e = assemble(h, 'eint')[0]; P = (gam - 1)*e; Tk = mu*MU_K*P/rho
            cols = {'r': X1, 'rho': shell(rho, w), 'eint': shell(e, w), 'T': shell(Tk, w), 'P_gas': shell(P, w)}
            jv = int(np.argmin(abs(TV - tj))); hv = bc.read_binary(vt[jv]); cols['E'] = shell(assemble(hv, 'vet_e')[0], w); cols['F_r'] = shell(assemble(hv, 'vet_f1')[0], w); dtv = str(np.asarray(hv['mb_data']['vet_e'][0]).dtype)
            D = np.full_like(X1, np.nan); dsrc = 'none (no vet_vet dump within 0.25 turnover)'; jj = int(np.argmin(abs(TVV - tj)))
            if abs(TVV[jj] - tj) < 0.25*tt:
                hh = bc.read_binary(vv[jj]); keys = list(hh['mb_data'].keys()); k = next((q for q in keys if 'd11' in q), keys[0]); D = shell(assemble(hh, k)[0], w); dsrc = '%s var %s t %.4e' % (os.path.basename(vv[jj]), k, TVV[jj])
            cols['D_rr'] = D; cols['kappa_R'] = np.full_like(X1, np.nan)
            base = OUT + 'm35zams_t%.4e' % tj; np.savez_compressed(base + '.npz', **cols, time=tj, cycle=cyc)
            Hp = ['m35zams: M35 ZAMS, shell averages (sin theta weighted, active cells), time %.6e s, cycle %d' % (tj, cyc), 'hydro_w %s (%s); vet %s (t %.6e, %s); D_rr: %s' % (os.path.basename(hw[j]), dt_, os.path.basename(vt[jv]), TV[jv], dtv, dsrc),
                  'EOS ideal (general_eos = gamma): gamma %s, mu %s; P_gas = (gamma-1) eint; T = mu m_u P_gas/(k_B rho) [K]; units cgs; E, F_r as dumped (vet_e, vet_f1, cgs); kappa_R blank; float32 promoted to float64' % (gam, mu),
                  'IC column file: %s; x1f in m35zams_x1grid.txt; input parameters in m35zams_PAR_DUMP.txt' % ic, 'columns: r rho eint T P_gas E F_r D_rr kappa_R (nan = blank)']
            np.savetxt(base + '.txt', np.column_stack([cols[q] for q in ('r', 'rho', 'eint', 'T', 'P_gas', 'E', 'F_r', 'D_rr', 'kappa_R')]), fmt='%.10e', header='\n'.join(Hp))
            S.append('  profile %s.txt: t %.6e cycle %d, %d rows, D_rr %s' % (os.path.basename(base), tj, cyc, len(X1), dsrc)); print(S[-1], flush=True)
open(OUT + 'LTOP_SUMMARY.txt', 'w').write('\n'.join(S) + '\n'); print('DONE', flush=True)
