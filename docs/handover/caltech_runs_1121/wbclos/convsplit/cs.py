"""cs.py: NOTE 12-01p comoving split of the energy flux (read only; CPU). Same dumps, grid assembly and shell means as
../convflux/cf.py (NOTE 11-30a). Per radial cell, sin(theta)-weighted shell means, each moment per dump, then the dump mean:
  F_lab      = <vet_f1>                                (lab-frame radiative flux as dumped)
  F_adv      = (4/3) <E v_r>                           (radiation enthalpy carried by the gas, D = I/3)
  F_adv_mean = (4/3) <E><v_r>,  F_adv_corr = F_adv - F_adv_mean   (mean-flow / correlated = convective part)
  F_com      = F_lab - F_adv                           (comoving radiative flux)
  F_enth     = <v_r h> - <v_r><h>, h = gamma e (gas);  F_enth_mean = <v_r><h>;  F_kin = <0.5 rho |v|^2 v_r>
  F_tot      = F_lab + <v_r h> + F_kin
The scheme's advective coefficient is a_d = v_d + D_db v_b (rad_vet_newton.cpp AdvectiveCoefficients), so the exact
term is <a_r E> with a_r = v_r (1 + D11) + D12 v_th + D13 v_ph. On the dumps where a vet_vet dump exists at the same time
(|dt| < 1 s) this is formed too (F_advD, F_advD_corr = <a_r E> - <a_r><E>), averaged over those dumps only (count in header);
if none falls inside the window, the latest vet_vet dump and its matching hydro_w/vet dump are added as a D-only dump.
Option --rtime N1,N2,...: radius history at those hydro_w dump numbers (prod IC-to-relaxed check, item B):
  column tau_R (kappa table from the deck, faces from x1grid.txt) -> median / mean r(tau=2/3), r(tau=1); shell <T> radii at
  T = 2e5, 1e5, 5e4 K; column mass above r = 12.8, 13.0, 13.2, 13.4 R_sun (MESA rsun 6.957e10).
usage: python cs.py OUTDIR [run ...] [--rtime 0,1,2,...]"""
import os, re, sys, glob, numpy as np
sys.path.insert(0, '/resnick/groups/carnegie_poc/jingze/rsgE_page/vispy_4de8168d'); import bin_convert as bc
J = '/resnick/groups/carnegie_poc/jingze/'; A_RAD = 7.5657332e-15; RS = 6.957e10; MU_U = 1.66053906660e-24; KB = 1.380649e-16
RUNS = [('bsg', 'M20 BSG', J + 'prod_c1_1124/bsg/', 'bsg3d', 1.503e6), ('m35mms', 'M35 MMS', J + 'prod_c1_1124/m35mms/', 'm35mms', 5.711e4),
        ('m35zams', 'M35 ZAMS', J + 'prod_c1_1124/m35zams/', 'm35zams', None),
        ('t9l62', 'M56 LBV radiative IC (t9l62)', J + 'prod_c4_1124/t9l62/', 't9l62', 2.434e6), ('t9mlt', 'M56 LBV (MLT IC)', J + 'prod_mlt_1125/t9mlt/', 't9l62', 5.154e5)]
args = sys.argv[1:]; RT = None
if '--rtime' in args: k = args.index('--rtime'); RT = [int(x) for x in args[k + 1].split(',')]; args = args[:k] + args[k + 2:]
OUT = args[0]; only = args[1:]; os.makedirs(OUT, exist_ok=True)
def hdr(f):
    t = open(f, 'rb').read(400).decode('latin1'); return float(re.search(r'time=(\S+)', t)[1])
def deck(d, k):
    m = re.search(r'^\s*%s\s*=\s*(\S+)' % k, open(d + 'deck.athinput').read(), re.M); return m[1] if m else None
def assemble(h, v):   # = cf.py
    lg = np.asarray(h['mb_logical']); n3, n2, n1 = np.asarray(h['mb_data'][v][0]).shape
    N3, N2, N1 = n3*(lg[:, 2].max() + 1), n2*(lg[:, 1].max() + 1), n1*(lg[:, 0].max() + 1); A = np.empty((N3, N2, N1)); X2 = np.empty(N2); X1 = np.empty(N1)
    for m in range(len(lg)):
        A[lg[m, 2]*n3:(lg[m, 2] + 1)*n3, lg[m, 1]*n2:(lg[m, 1] + 1)*n2, lg[m, 0]*n1:(lg[m, 0] + 1)*n1] = np.asarray(h['mb_data'][v][m], float)
        X2[lg[m, 1]*n2:(lg[m, 1] + 1)*n2] = np.asarray(h['mb_x2v'][m]); X1[lg[m, 0]*n1:(lg[m, 0] + 1)*n1] = np.asarray(h['mb_x1v'][m])
    return A, X1, X2
def shell(A, w): return (A*w[None, :, None]).sum(axis=(0, 1))/(w.sum()*A.shape[0])
def kaptab(f):   # he_opac_table, bilinear in log T, log rho, clamped (= the code)
    from scipy.interpolate import RegularGridInterpolator as RGI
    L = open(f).read().splitlines(); gi = [i for i, l in enumerate(L) if l.startswith('# grid')][0]
    h = L[gi + 1].lstrip('#').split(); nT, nD = int(h[0]), int(h[1]); lT0, dlT, lD0, dlD = map(float, h[2:6])
    v = np.array([float(x) for x in [l for l in L if l.strip() and not l.startswith('#')][:nT*nD]]).reshape(nT, nD)
    fk = RGI((lT0 + dlT*np.arange(nT), lD0 + dlD*np.arange(nD)), v)
    return lambda T, rho: 10**fk(np.stack([np.clip(np.log10(T), lT0, lT0 + dlT*(nT - 1)), np.clip(np.log10(rho), lD0, lD0 + dlD*(nD - 1))], -1))
NAMES = ['r', 'T_rad', 'F_lab', 'F_com', 'F_adv', 'F_adv_mean', 'F_adv_corr', 'F_enth', 'F_enth_mean', 'F_kin', 'F_tot']
NAMESD = ['F_advD', 'F_advD_corr', 'F_adv13_sameDumps']
for tag, lab, d, pre, tt in RUNS:
    if only and tag not in only: continue
    gam = float(deck(d, 'gamma'))
    hw = sorted(glob.glob(d + 'bin/%s.hydro_w.*.bin' % pre)); T = np.array([hdr(f) for f in hw])
    vt = sorted(glob.glob(d + 'bin/%s.vet.*.bin' % pre)); TV = np.array([hdr(f) for f in vt])
    vv = sorted(glob.glob(d + 'bin/%s.vet_vet.*.bin' % pre)); TVV = np.array([hdr(f) for f in vv]) if vv else np.array([])
    picks = list(range(len(hw) - 10, len(hw))) if tt is None else sorted(set(int(np.argmin(abs(T - x))) for x in np.linspace(T[-1] - tt, T[-1], 10)))
    dpick = [j for j in picks if len(TVV) and abs(TVV - T[j]).min() < 1.0]; extra = []
    if not dpick and len(TVV):   # D-only dump: latest vet_vet with a matching hydro_w
        for tv in TVV[::-1]:
            j = int(np.argmin(abs(T - tv)))
            if abs(T[j] - tv) < 1.0: extra = [j]; break
    acc = {k: [] for k in NAMES[1:]}; accD = {k: [] for k in NAMESD}; used = []
    for j in picks + extra:
        h = bc.read_binary(hw[j]); t = float(h['time'])
        rho, X1, X2 = assemble(h, 'dens'); w = np.sin(X2); e = assemble(h, 'eint')[0]; vr = assemble(h, 'velx')[0]
        vth = assemble(h, 'vely')[0]; vph = assemble(h, 'velz')[0]; del h
        jv = int(np.argmin(abs(TV - t))); hv = bc.read_binary(vt[jv]); E = assemble(hv, 'vet_e')[0]; F1 = assemble(hv, 'vet_f1')[0]; del hv
        vr_m = shell(vr, w); E_m = shell(E, w)
        if j in picks:
            H = gam*e; H_m = shell(H, w); Fl = shell(F1, w); Fa = (4/3)*shell(E*vr, w); Fam = (4/3)*E_m*vr_m; Fe_ = shell(vr*H, w)
            Fk = shell(0.5*rho*(vr**2 + vth**2 + vph**2)*vr, w)
            for k_, v_ in (('T_rad', (E_m/A_RAD)**0.25), ('F_lab', Fl), ('F_com', Fl - Fa), ('F_adv', Fa), ('F_adv_mean', Fam), ('F_adv_corr', Fa - Fam),
                           ('F_enth', Fe_ - vr_m*H_m), ('F_enth_mean', vr_m*H_m), ('F_kin', Fk), ('F_tot', Fl + Fe_ + Fk)): acc[k_].append(v_)
            del H
        if j in dpick or j in extra:
            jw = int(np.argmin(abs(TVV - t))); hd = bc.read_binary(vv[jw])
            ar = vr*(1 + assemble(hd, 'vet_d11')[0]) + assemble(hd, 'vet_d12')[0]*vth + assemble(hd, 'vet_d13')[0]*vph; del hd
            aE = shell(ar*E, w); accD['F_advD'].append(aE); accD['F_advD_corr'].append(aE - shell(ar, w)*E_m); accD['F_adv13_sameDumps'].append((4/3)*shell(E*vr, w))
            used.append('D from %s (t %.6e)' % (os.path.basename(vv[jw]), TVV[jw]))
        del rho, e, vr, vth, vph, E, F1
        used.append('%s (t %.6e) + %s (t %.6e)%s' % (os.path.basename(hw[j]), t, os.path.basename(vt[jv]), TV[jv], ' [D-only]' if j in extra else ''))
        print(tag, used[-1], flush=True)
    cols = {k: np.mean(np.array(v), axis=0) for k, v in acc.items()}; cols['r'] = X1
    nD = len(accD['F_advD']); colsD = {k: (np.mean(np.array(v), axis=0) if nD else np.full_like(X1, np.nan)) for k, v in accD.items()}
    Hd = ['%s: %s; sin(theta)-weighted shell means per radial cell, averaged over %d hydro_w+vet dumps t %.6e-%.6e s (same picks as cf.py); D-tensor columns from %d dump(s)' % (tag, lab, len(picks), T[picks[0]], T[picks[-1]], nD),
          'source %s; gamma %s; h = gamma eint; E = vet_e, F_lab = vet_f1; T_rad = (<E>/a)^(1/4)' % (d, gam),
          'F_com = F_lab - (4/3)<E v_r>; F_adv_mean = (4/3)<E><v_r>; F_adv_corr = (4/3)(<E v_r> - <E><v_r>); F_enth = <v_r h> - <v_r><h>; F_enth_mean = <v_r><h>; F_kin = <0.5 rho v^2 v_r>; F_tot = F_lab + <v_r h> + F_kin',
          'D columns (exact scheme term a_r = v_r(1+D11) + D12 v_th + D13 v_ph): F_advD = <a_r E>, F_advD_corr = <a_r E> - <a_r><E>, F_adv13_sameDumps = (4/3)<E v_r> on the same dumps',
          'dumps: ' + '; '.join(used), 'columns: ' + ' '.join(NAMES + NAMESD)]
    base = OUT + '%s_convsplit' % tag
    np.savetxt(base + '.txt', np.column_stack([cols[k] for k in NAMES] + [colsD[k] for k in NAMESD]), fmt='%.8e', header='\n'.join(Hd))
    # summary: Fe band (T_rad 1.3e5-2.6e5 K) and He/H band (2.0e4-7e4 K, inside the photosphere: F_lab > 0.9 F_tot region not imposed)
    with open(base + '_summary.txt', 'w') as S:
        S.write('# %s: fractions of F_tot; per band: at the radius where (F_adv_corr + F_enth + F_kin)/F_tot is largest, and the band mean\n' % tag)
        S.write('# band r[Rsun] T_rad  F_com F_adv_corr F_adv_mean F_enth F_enth_mean F_kin | F_lab/F_tot | D: F_advD_corr/F_tot\n')
        for bn, lo, hi in (('Fe', 1.3e5, 2.6e5), ('HeH', 2.0e4, 7.0e4)):
            m = (cols['T_rad'] >= lo) & (cols['T_rad'] <= hi)
            if not m.any(): S.write('%s none\n' % bn); continue
            ft = cols['F_tot']; cv = (cols['F_adv_corr'] + cols['F_enth'] + cols['F_kin'])/ft; i = np.where(m)[0][np.argmax(np.where(m, cv, -np.inf)[m])]
            for nm_, sel in (('peak', [i]), ('mean', np.where(m)[0])):
                q = lambda k: np.mean(cols[k][sel]/ft[sel])
                S.write('%s %s %.3f %.3e  %.4f %.4f %.4f %.4f %.4f %.4f | %.4f | %.4f\n' % (bn, nm_, np.mean(X1[sel])/RS, np.mean(cols['T_rad'][sel]), q('F_com'), q('F_adv_corr'), q('F_adv_mean'), q('F_enth'), q('F_enth_mean'), q('F_kin'), q('F_lab'), np.mean(colsD['F_advD_corr'][sel]/ft[sel])))
    print('WROTE', base, flush=True)
    if RT and tag in ('m35mms', 'm35zams'):   # item B radius history
        kap = kaptab(deck(d, 'he_opac_table')); mu = float(deck(d, 'mu'))
        rf = np.loadtxt(d + pre + '.x1grid.txt', comments='#').ravel()
        with open(OUT + '%s_rtime.txt' % tag, 'w') as R:
            R.write('# %s radius history: dump t[d] r23_med r23_mean r1_med rT2e5 rT1e5 rT5e4 [Rsun 6.957e10] Sigma_above(12.8,13.0,13.2,13.4 Rsun) [g/cm2]; T_gas = (gamma-1) mu m_u eint/(k rho), <T> = sin-weighted shell mean\n' % tag)
            for n in RT:
                f = d + 'bin/%s.hydro_w.%05d.bin' % (pre, n)
                if not os.path.exists(f): continue
                h = bc.read_binary(f); t = float(h['time']); rho, X1, X2 = assemble(h, 'dens'); e = assemble(h, 'eint')[0]; del h
                if len(rf) != len(X1) + 1: rf = np.r_[X1[0] - 0.5*(X1[1] - X1[0]), 0.5*(X1[1:] + X1[:-1]), X1[-1] + 0.5*(X1[-1] - X1[-2])]
                w = np.sin(X2); Tg = (gam - 1)*mu*MU_U*e/(KB*rho); dr = np.diff(rf)
                kr = kap(Tg, rho)*rho*dr[None, None, :]; tf = np.concatenate([np.cumsum(kr[..., ::-1], -1)[..., ::-1], np.zeros(kr.shape[:2] + (1,))], -1)   # tau at faces
                def rc(tc):
                    i = (tf >= tc).sum(-1) - 1; i = np.clip(i, 0, len(rf) - 2); t0 = np.take_along_axis(tf, i[..., None], -1)[..., 0]; t1 = np.take_along_axis(tf, i[..., None] + 1, -1)[..., 0]
                    return rf[i] + dr[i]*(t0 - tc)/np.maximum(t0 - t1, 1e-300)
                r23 = rc(2/3); r1 = rc(1.0); W = np.broadcast_to(w[None, :], r23.shape)
                Tm = shell(Tg, w); rT = [np.interp(np.log(x), np.log(Tm[::-1]), X1[::-1]) for x in (2e5, 1e5, 5e4)]
                rm = shell(rho, w); Sg = [np.sum((rm*dr)[X1 >= q*RS]) for q in (12.8, 13.0, 13.2, 13.4)]
                R.write('%d %.4f %.4f %.4f %.4f %.4f %.4f %.4f %.4e %.4e %.4e %.4e\n' % (n, t/86400, np.median(r23)/RS, np.average(r23, weights=W)/RS, np.median(r1)/RS, *(np.array(rT)/RS), *Sg))
                print(tag, 'rtime', n, flush=True); del rho, e, Tg, kr, tf
