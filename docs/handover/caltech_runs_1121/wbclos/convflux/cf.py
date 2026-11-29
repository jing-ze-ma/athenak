"""cf.py: NOTE 11-30a convective-flux shell means (read only). sin(theta)-weighted shell means per radial cell, active cells,
averaged over ~10 hydro_w dumps spanning the last convective turnover (turnover from ../SUMMARY.txt; m35zams: last 10 dumps)."""
import os, re, sys, glob, numpy as np
sys.path.insert(0, '/resnick/groups/carnegie_poc/jingze/rsgE_page/vispy_4de8168d'); import bin_convert as bc
J = '/resnick/groups/carnegie_poc/jingze/'; OUT = sys.argv[1]; os.makedirs(OUT, exist_ok=True)
RUNS = [('bsg', 'M20 BSG', J + 'prod_c1_1124/bsg/', 'bsg3d', 1.503e6), ('m35mms', 'M35 MMS', J + 'prod_c1_1124/m35mms/', 'm35mms', 5.711e4),
        ('t9mlt', 'M56 LBV (MLT IC)', J + 'prod_mlt_1125/t9mlt/', 't9l62', 5.154e5), ('t9l62', 'M56 LBV radiative IC (t9l62)', J + 'prod_c4_1124/t9l62/', 't9l62', 2.434e6),
        ('m35zams', 'M35 ZAMS', J + 'prod_c1_1124/m35zams/', 'm35zams', None)]
only = sys.argv[2:] 
def hdr(f):
    t = open(f, 'rb').read(400).decode('latin1'); return float(re.search(r'time=(\S+)', t)[1])
def deck(d, k):
    m = re.search(r'^\s*%s\s*=\s*(\S+)' % k, open(d + 'deck.athinput').read(), re.M); return m[1] if m else None
def assemble(h, v):
    lg = np.asarray(h['mb_logical']); n3, n2, n1 = np.asarray(h['mb_data'][v][0]).shape
    N3, N2, N1 = n3*(lg[:, 2].max() + 1), n2*(lg[:, 1].max() + 1), n1*(lg[:, 0].max() + 1); A = np.empty((N3, N2, N1)); X2 = np.empty(N2); X1 = np.empty(N1)
    for m in range(len(lg)):
        A[lg[m, 2]*n3:(lg[m, 2] + 1)*n3, lg[m, 1]*n2:(lg[m, 1] + 1)*n2, lg[m, 0]*n1:(lg[m, 0] + 1)*n1] = np.asarray(h['mb_data'][v][m], float)
        X2[lg[m, 1]*n2:(lg[m, 1] + 1)*n2] = np.asarray(h['mb_x2v'][m]); X1[lg[m, 0]*n1:(lg[m, 0] + 1)*n1] = np.asarray(h['mb_x1v'][m])
    return A, X1, X2
def shell(A, w): return (A*w[None, :, None]).sum(axis=(0, 1))/(w.sum()*A.shape[0])
NAMES = ['r', 'rho', 'F_r', 'v_r_rms', 'v_t_rms', 'F_conv', 'F_kin', 'P_turb', 'f_conv', 'v_r_mean', 'F_conv_mw']
for tag, lab, d, pre, tt in RUNS:
    if only and tag not in only: continue
    gam, mu = float(deck(d, 'gamma')), deck(d, 'mu')
    hw = sorted(glob.glob(d + 'bin/%s.hydro_w.*.bin' % pre)); T = np.array([hdr(f) for f in hw])
    vt = sorted(glob.glob(d + 'bin/%s.vet.*.bin' % pre)); TV = np.array([hdr(f) for f in vt])
    if tt is None: picks = list(range(len(hw) - 10, len(hw)))
    else: picks = sorted(set(int(np.argmin(abs(T - x))) for x in np.linspace(T[-1] - tt, T[-1], 10)))
    acc = {k: [] for k in NAMES[1:]}; used = []; dts = set()
    for j in picks:
        h = bc.read_binary(hw[j]); t = float(h['time']); keys = list(h['mb_data'].keys())
        dts.add('hydro_w ' + str(np.asarray(h['mb_data']['dens'][0]).dtype))
        rho, X1, X2 = assemble(h, 'dens'); w = np.sin(X2); e = assemble(h, 'eint')[0]; vr = assemble(h, 'velx')[0]
        vth = assemble(h, 'vely')[0]; vph = assemble(h, 'velz')[0]; del h
        H = gam*e  # e + p, p = (gamma-1) e
        vr_m = shell(vr, w); H_m = shell(H, w); mvr = rho*vr; mvr_m = shell(mvr, w)
        acc['rho'].append(shell(rho, w)); acc['v_r_mean'].append(vr_m)
        acc['v_r_rms'].append(np.sqrt(shell(vr**2, w))); acc['v_t_rms'].append(np.sqrt(shell(vth**2 + vph**2, w)))
        acc['F_conv'].append(shell(vr*H, w) - vr_m*H_m)
        acc['F_conv_mw'].append(shell(mvr*(H/rho), w) - mvr_m*shell(H/rho, w))
        acc['F_kin'].append(shell(0.5*rho*(vr**2 + vth**2 + vph**2)*vr, w)); acc['P_turb'].append(shell(rho*vr**2, w))
        del rho, e, vr, vth, vph, H, mvr
        jv = int(np.argmin(abs(TV - t))); hv = bc.read_binary(vt[jv]); dts.add('vet ' + str(np.asarray(hv['mb_data']['vet_f1'][0]).dtype))
        acc['F_r'].append(shell(assemble(hv, 'vet_f1')[0], w)); del hv
        used.append('%s (t %.6e, cycle %d) + %s (t %.6e)' % (os.path.basename(hw[j]), t, int(re.search(r'cycle=(\d+)', open(hw[j], 'rb').read(400).decode('latin1'))[1]), os.path.basename(vt[jv]), TV[jv]))
        print(tag, used[-1], flush=True)
    cols = {k: np.mean(np.array(v), axis=0) for k, v in acc.items()}; cols['r'] = X1
    cols['f_conv'] = cols['F_conv']/(cols['F_conv'] + cols['F_r'])
    tspan = T[picks[-1]] - T[picks[0]]
    Hd = ['%s: %s; sin(theta)-weighted shell means per radial cell (active cells, no ghosts), averaged over %d hydro_w dumps, t %.6e-%.6e s (span %.3e s; %s)' % (tag, lab, len(picks), T[picks[0]], T[picks[-1]], tspan, 'last 10 dumps' if tt is None else 'turnover estimate %.3e s from ../SUMMARY.txt, 10 targets evenly over the last turnover' % tt),
          'source dir %s; dtypes read: %s (all promoted to float64 before averaging)' % (d, ', '.join(sorted(dts))),
          'EOS ideal gas gamma %s (mu %s); e = eint (internal energy density), p = (gamma-1) e, e + p = gamma e; cgs; <.> = sin(theta)-weighted shell mean, each moment formed per dump then averaged over dumps' % (gam, mu),
          'F_r = <vet_f1> (radiative flux as dumped, nearest vet dump to each hydro_w dump); v_r_rms = sqrt(<v_r^2>); v_t_rms = sqrt(<v_theta^2 + v_phi^2>) (no mean subtracted)',
          'F_conv = <v_r (e+p)> - <v_r><e+p>; F_kin = <0.5 rho |v|^2 v_r>; P_turb = <rho v_r^2>; f_conv = F_conv/(F_conv + F_r) (from dump-averaged F_conv, F_r)',
          'extras: v_r_mean = <v_r>; F_conv_mw = <rho v_r h> - <rho v_r><h>, h = (e+p)/rho',
          'dumps used: ' + '; '.join(used), 'columns: ' + ' '.join(NAMES)]
    base = OUT + '%s_convflux' % tag
    np.savez_compressed(base + '.npz', **cols, t_dumps=T[picks], hydro_w_files=np.array([os.path.basename(hw[j]) for j in picks]), header='\n'.join(Hd))
    np.savetxt(base + '.txt', np.column_stack([cols[k] for k in NAMES]), fmt='%.10e', header='\n'.join(Hd))
    print('WROTE', base, len(picks), 'dumps', tspan, flush=True)
