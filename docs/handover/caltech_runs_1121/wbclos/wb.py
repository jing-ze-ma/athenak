"""wb.py: NOTE 29h shell-averaged profiles of the Caltech production runs (read only). Ideal gas (general_eos = gamma): P_gas = (gamma-1) eint, T = mu m_u P/(k_B rho). sin(theta)-weighted shell means on the spherical-polar grid, active cells only."""
import os, re, sys, glob, shutil, numpy as np
sys.path.insert(0, '/resnick/groups/carnegie_poc/jingze/rsgE_page/vispy_4de8168d'); import bin_convert as bc
J = '/resnick/groups/carnegie_poc/jingze/'; OUT = sys.argv[1]; os.makedirs(OUT, exist_ok=True)
RUNS = [('bsg', 'M20 BSG', J + 'prod_c1_1124/bsg/', 'bsg3d'), ('m35mms', 'M35 MMS', J + 'prod_c1_1124/m35mms/', 'm35mms'),
        ('t9mlt', 'M56 LBV (MLT IC)', J + 'prod_mlt_1125/t9mlt/', 't9l62'), ('t9l62', 'M56 LBV radiative IC (t9l62)', J + 'prod_c4_1124/t9l62/', 't9l62')]
MU_K = 1.66053906660e-24/1.380649e-16
def hdr(f):
    t = open(f, 'rb').read(400).decode('latin1'); return float(re.search(r'time=(\S+)', t)[1]), int(re.search(r'cycle=(\d+)', t)[1])
def deck(d, k):
    m = re.search(r'^\s*%s\s*=\s*(\S+)' % k, open(d + 'deck.athinput').read(), re.M); return m[1] if m else None
def assemble(h, v):
    lg = np.asarray(h['mb_logical']); n3, n2, n1 = np.asarray(h['mb_data'][v][0]).shape
    N3, N2, N1 = n3*(lg[:, 2].max() + 1), n2*(lg[:, 1].max() + 1), n1*(lg[:, 0].max() + 1); A = np.empty((N3, N2, N1)); X2 = np.empty(N2)
    for m in range(len(lg)):
        A[lg[m, 2]*n3:(lg[m, 2] + 1)*n3, lg[m, 1]*n2:(lg[m, 1] + 1)*n2, lg[m, 0]*n1:(lg[m, 0] + 1)*n1] = np.asarray(h['mb_data'][v][m], float)
        X2[lg[m, 1]*n2:(lg[m, 1] + 1)*n2] = np.asarray(h['mb_x2v'][m])
    X1 = np.empty(N1)
    for m in range(len(lg)): X1[lg[m, 0]*n1:(lg[m, 0] + 1)*n1] = np.asarray(h['mb_x1v'][m])
    return A, X1, X2
def shell(A, w): return (A*w[None, :, None]).sum(axis=(0, 1))/(w.sum()*A.shape[0])
summary = []
for tag, lab, d, pre in RUNS:
    mu, gam = float(deck(d, 'mu')), float(deck(d, 'gamma')); ic = deck(d, 'he_ic_file')
    hw = sorted(glob.glob(d + 'bin/%s.hydro_w.*.bin' % pre)); T = np.array([hdr(f)[0] for f in hw])
    vt = sorted(glob.glob(d + 'bin/%s.vet.*.bin' % pre)); TV = np.array([hdr(f)[0] for f in vt])
    vv = sorted(glob.glob(d + 'bin/%s.vet_vet.*.bin' % pre)); TVV = np.array([hdr(f)[0] for f in vv]) if vv else np.array([])
    rst = sorted(glob.glob(d + 'rst/*.rst')); trst, crst = hdr(rst[-1]) if rst and open(rst[-1], 'rb').read(30).startswith(b'Athena') else (None, None)
    raw = open(hw[-1], 'rb').read(3000000); i = raw.find(b'<par_end>'); par = raw[:i].decode('latin1') if i > 0 else ''
    open(OUT + '%s_PAR_DUMP.txt' % tag, 'w').write(par); shutil.copy(glob.glob(d + '*.x1grid.txt')[0], OUT + '%s_x1grid.txt' % tag)
    # turnover from the last dump
    h = bc.read_binary(hw[-1]); vr, X1, X2 = assemble(h, 'velx'); w = np.sin(X2); vm = shell(vr, w); vrms = np.sqrt(np.maximum(shell(vr**2, w) - vm**2, 0))
    rmax = X1.max(); sel = (vrms > 0.2*vrms.max()) & (X1 < 0.98*rmax); dr = np.gradient(X1); tt = (dr[sel]/np.maximum(vrms[sel], 1e-30)).sum()
    picks = [len(hw) - 1]
    for f in ((0.5, 1.0) if tag == 't9l62' else (0.75, 1.5)):
        j = int(np.argmin(abs(T - (T[-1] - f*tt))))
        if j not in picks: picks.append(j)
    summary.append('- %s (%s): %d hydro_w dumps t %.4e-%.4e s; last rst %s; turnover estimate %.3e s (picks at 0.75 and 1.5 turnovers before the last dump; t9l62 at 0.5 and 1.0, its run spans about 1.1 turnovers) (sum dr / v_rms over cells with v_rms > 0.2 max, r < 0.98 r_max; %d cells); picked dump times %s; mu %s gamma %s; IC %s' % (tag, lab, len(hw), T[0], T[-1], '%s (t %.4e, cycle %s)' % (os.path.basename(rst[-1]), trst, crst) if trst else 'n/a', tt, sel.sum(), ', '.join('%.4e' % T[j] for j in sorted(picks)), mu, gam, ic))
    for j in sorted(picks):
        h = bc.read_binary(hw[j]); t, cyc = float(h['time']), int(h['cycle']); dt_ = str(np.asarray(h['mb_data']['dens'][0]).dtype)
        rho, X1, X2 = assemble(h, 'dens'); w = np.sin(X2); e, _, _ = assemble(h, 'eint'); P = (gam - 1)*e; Tk = mu*MU_K*P/rho
        cols = {'r': X1, 'rho': shell(rho, w), 'eint': shell(e, w), 'T': shell(Tk, w), 'P_gas': shell(P, w)}
        jv = int(np.argmin(abs(TV - t))); hv = bc.read_binary(vt[jv]); E, _, _ = assemble(hv, 'vet_e'); F, _, _ = assemble(hv, 'vet_f1'); cols['E'] = shell(E, w); cols['F_r'] = shell(F, w); tv = TV[jv]; dtv = str(np.asarray(hv['mb_data']['vet_e'][0]).dtype)
        D = np.full_like(X1, np.nan); dsrc = 'none'
        if len(TVV):
            jj = int(np.argmin(abs(TVV - t)))
            if abs(TVV[jj] - t) < 0.25*tt:
                hh = bc.read_binary(vv[jj]); keys = list(hh['mb_data'].keys()); k = next((x for x in keys if 'd11' in x or x.endswith('11')), keys[0]); Dd, _, _ = assemble(hh, k); D = shell(Dd, w); dsrc = '%s var %s (vars %s) t %.4e' % (os.path.basename(vv[jj]), k, keys, TVV[jj])
        cols['D_rr'] = D; cols['kappa_R'] = np.full_like(X1, np.nan)
        base = OUT + '%s_t%.4e' % (tag, t); np.savez_compressed(base + '.npz', **cols, time=t, cycle=cyc)
        H = ['%s: %s, shell averages (sin theta weighted, active cells), time %.6e s, cycle %d' % (tag, lab, t, cyc), 'hydro_w %s (%s); vet %s (t %.6e, %s); D_rr: %s' % (os.path.basename(hw[j]), dt_, os.path.basename(vt[jv]), tv, dtv, dsrc),
             'EOS ideal (general_eos = gamma): gamma %s, mu %s; P_gas' % (gam, mu) + ' = (gamma-1) eint; T = mu m_u P_gas/(k_B rho) [K]; units cgs; E, F_r as dumped (vet_e, vet_f1, cgs); kappa_R blank', 'IC column file: %s; x1f in %s_x1grid.txt; input parameters in %s_PAR_DUMP.txt' % (ic, tag, tag),
             'columns: r rho eint T P_gas E F_r D_rr kappa_R (nan = blank)']
        np.savetxt(base + '.txt', np.column_stack([cols[k] for k in ('r', 'rho', 'eint', 'T', 'P_gas', 'E', 'F_r', 'D_rr', 'kappa_R')]), fmt='%.10e', header='\n'.join(H))
        summary.append('  - %s.txt: t %.6e cycle %d, %d rows, D_rr %s' % (os.path.basename(base), t, cyc, len(X1), 'yes' if dsrc != 'none' else 'no vet_vet within 0.25 turnover'))
open(OUT + 'SUMMARY.txt', 'w').write('\n'.join(summary) + '\n'); print('\n'.join(summary))
