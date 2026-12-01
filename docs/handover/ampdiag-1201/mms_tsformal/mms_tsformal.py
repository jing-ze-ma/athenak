#!/usr/bin/env python3
"""AMPCPU mms_tsformal (Jing-Ze Ma with Claude Opus 5.5, 12-01): the code's L(t) vs the LTE formal solution of its own T field.
Per dump (hydro_w + the matching vet/m1 dump of the same output number):
  CODE : the code's radial flux vet_f1 (or m1_f1): L at the R_ph radius and at the top cell
  3D   : LTE formal solution S = sigma T^4/pi, chi = kappa_R rho, short characteristics with Fourier-shift lateral
         interpolation (no numerical diffusion), NMU Gauss-Legendre mu x NPHI azimuths, up+down; periodic wedge as a
         locally Cartesian layer stack (lateral cell = r dtheta)
  COL  : the same solver without lateral shift (= lcrt / zams_patcorr column method)
  T^4 at the tau = 2/3 surface per column.
Outputs: L series and detrended rms + ratios; per-block temporal vs spatial rms; block scaling of the block-sum rms
(zams_patcorr block loop: block s cells, 'scaled' = rms * s / l1, l1 = 1/e correlation length of the COL map), for CODE/3D/COL.
T: ideal gas from eint (--mu, --gamma), or --trad: T = (vet_e/a)^(1/4) (general EOS runs; T_gas = T_rad to 0.5 % at tau>0.01).
Usage: python3 mms_tsformal.py --vett <athenak>/tests/vet_clean --table ROSS.txt [--mu 0.6215 --gamma 1.6666667 | --trad]
          [--radid vet (rad dump id; if that file is missing: --hst RUN.user.hst gives the code L_top, R_ph code column NaN)] [--wedge 0.3490658504] [--nmu 6 --nphi 16] OUTDIR hydro_w.*.bin
Writes OUTDIR/mms_tsformal.txt and OUTDIR/mms_tsformal.npz (maps float32). ~3 min per 336x256x256 dump on 8 threads, ~6 GB."""
import sys, os, re, argparse, numpy as np, scipy.fft as sf
ap = argparse.ArgumentParser(); ap.add_argument('--vett', required=True); ap.add_argument('--table', required=True)
ap.add_argument('--mu', type=float); ap.add_argument('--gamma', type=float, default=5/3); ap.add_argument('--trad', action='store_true')
ap.add_argument('--radid', default='vet'); ap.add_argument('--hst', default=None); ap.add_argument('--wedge', type=float, default=0.3490658504)
ap.add_argument('--nmu', type=int, default=6); ap.add_argument('--nphi', type=int, default=16); ap.add_argument('--threads', type=int, default=8)
ap.add_argument('out'); ap.add_argument('dumps', nargs='+'); a = ap.parse_args()
sys.path.insert(0, a.vett); import vett
SIG, AR, MUK, W = 5.670374419e-5, 7.565723e-15, 1.66053907e-24/1.380649e-16, a.threads

def table(fn):
    v = []; g = None
    for l in open(fn):
        if l.startswith('#'):
            p = l[1:].split()
            if g is None and len(p) == 6:
                try: g = [int(p[0]), int(p[1])] + [float(x) for x in p[2:]]
                except ValueError: pass
        elif l.strip(): v.append(float(l))
    return (np.array(v).reshape(g[0], g[1]),) + tuple(g[2:])
KR = table(a.table)
def kappa(rho, T):
    t, t0, dt, d0, dd = KR; x = np.clip((np.log10(T) - t0)/dt, 0, t.shape[0] - 1.000001); y = np.clip((np.log10(rho) - d0)/dd, 0, t.shape[1] - 1.000001)
    i, j = x.astype(int), y.astype(int); fx, fy = x - i, y - j
    return 10**((1-fx)*(1-fy)*t[i, j] + fx*(1-fy)*t[i+1, j] + (1-fx)*fy*t[i, j+1] + fx*fy*t[i+1, j+1])

def lin(I0, S0, S1, D):
    e = np.exp(-D); a_ = np.where(D > 1e-4, (1 - e)/np.maximum(D, 1e-12), 1 - D/2 + D*D/6)
    return I0*e + S1*(1 - a_) + S0*(a_ - e)

def formal(chi, S, rf, dth, lateral):
    """chi, S (nr, n2, n3) inner -> outer; returns Fz at cell centres (nr, n2, n3) and F at the outer face."""
    nr, n2, n3 = chi.shape; rc = 0.5*(rf[1:] + rf[:-1]); dr = np.diff(rf); dk = np.diff(rc)
    x, w = np.polynomial.legendre.leggauss(a.nmu); mus, wts = (x + 1)/2, w/2
    k1 = 2*np.pi*sf.fftfreq(n2)[:, None]; k2 = 2*np.pi*sf.rfftfreq(n3)[None, :]
    sh = lambda fh, s1, s2: sf.irfft2(fh*np.exp(-1j*(k1*s1 + k2*s2)), s=(n2, n3), workers=W)
    if lateral: Lc = [sf.rfft2(np.log(c), workers=W) for c in chi]; Ls = [sf.rfft2(np.log(s), workers=W) for s in S]
    phis = (np.arange(a.nphi) + 0.5)*2*np.pi/a.nphi if lateral else [0.0]
    Fz = np.zeros((nr, n2, n3)); Ft = np.zeros((n2, n3))
    for mu, wm in zip(mus, wts):
        tn = np.sqrt(1 - mu*mu)/mu
        for ph in phis:
            fac = 2*np.pi*wm*mu/len(phis)
            for up in (True, False):
                ks = range(1, nr) if up else range(nr - 2, -1, -1)
                I = S[0].copy() if up else S[-1]*(1 - np.exp(-chi[-1]*0.5*dr[-1]/mu)); Fz[0 if up else -1] += (fac if up else -fac)*I
                for k in ks:
                    q = k - 1 if up else k + 1; d = dk[min(k, q)]
                    if lateral:
                        s1, s2 = d*tn*np.cos(ph)/(rc[k]*dth), d*tn*np.sin(ph)/(rc[k]*dth)
                        cu, su = np.exp(sh(Lc[q], s1, s2)), np.exp(sh(Ls[q], s1, s2))
                        I = np.exp(sh(sf.rfft2(np.log(np.maximum(I, 1e-300)), workers=W), s1, s2))
                    else: cu, su = chi[q], S[q]
                    I = lin(I, su, S[k], 0.5*(cu + chi[k])*d/mu); Fz[k] += (fac if up else -fac)*I
                if up: Ft += fac*lin(I, S[-1], S[-1], chi[-1]*0.5*dr[-1]/mu)
    return Fz, Ft

def corrlen(m):
    c = m/m.mean() - 1; A = np.real(np.fft.ifft2(abs(np.fft.fft2(c))**2)); A /= A[0, 0]; return max(int(np.argmax(A[0] < np.exp(-1))), 1)

def hstL(t):
    """code L_top [Lsun] from user.hst at the row nearest t (column named L_top*, converted x4pi/Omega if it is the wedge value)"""
    lab = None; d = []
    for l in open(a.hst):
        if l.startswith('#'):
            if '[1]=' in l: lab = re.findall(r'\[\d+\]=(\S+)', l)
        elif l.strip(): d.append([float(x) for x in l.split()])
    d = np.array(d); j = [i for i, n in enumerate(lab) if n.lower().startswith('l_top')][0]; i = np.argmin(abs(d[:, 0] - t))
    return d[i, j]/3.828e33
rows, maps, Lg = [], {k: [] for k in ('F1ph', 'F1top', 'F3ph', 'F3top', 'Fcph', 'Fctop', 'T4')}, []
for f in sorted(a.dumps):
    h = vett.read_bin(f); fr = re.sub(r'\.hydro_w\.', '.%s.' % a.radid, f)
    tr = lambda x: np.ascontiguousarray(np.transpose(x, (2, 1, 0)))           # (phi, theta, r) -> (r, theta, phi)
    rho = tr(h['dens'])
    if os.path.exists(fr):
        g = vett.read_bin(fr); en = [n for n in g['_names'] if n.endswith('_e')][0]; fn = [n for n in g['_names'] if n.endswith('_f1')][0]
        En, F1 = tr(g[en]), tr(g[fn])
    else:                                                                      # no rad dump: code L from user.hst (L_top), maps NaN
        En = F1 = None
    T = (En/AR)**0.25 if (a.trad and En is not None) else (a.gamma - 1)*a.mu*MUK*tr(h['eint'])/rho
    rf = h['_x1f']; rc = 0.5*(rf[1:] + rf[:-1]); nr, n2, n3 = rho.shape; dth = a.wedge/n2
    chi = kappa(rho, T)*rho; dz = np.diff(rf)[:, None, None]; tau = np.cumsum((chi*dz)[::-1], 0)[::-1]; tc = tau - 0.5*chi*dz
    i0 = int(np.nonzero(tau.min((1, 2)) >= 1000)[0].max()); kph = int(np.argmin(abs(np.median(tc, (1, 2)) - 2/3)))
    kk = np.maximum(np.argmax(tc < 2/3, axis=0), 1); J, K = np.indices(kk.shape); ta, tb = tc[kk-1, J, K], tc[kk, J, K]
    w = np.clip(np.log(ta/(2/3))/np.log(ta/np.maximum(tb, 1e-30)), 0, 1); T4 = ((1-w)*T[kk-1, J, K] + w*T[kk, J, K])**4
    s = slice(i0, nr); S = SIG*T[s]**4/np.pi
    Fc, Fct = formal(chi[s], S, rf[i0:], dth, False); F3, F3t = formal(chi[s], S, rf[i0:], dth, True)
    L = lambda F, r: 4*np.pi*r**2*F.mean()/3.828e33; k = kph - i0
    if F1 is None:
        Lh = hstL(h['time']); F1 = np.full((nr, n2, n3), np.nan); En = AR*T**4; lph, ltop = np.nan, Lh
    else: lph, ltop = L(F1[kph], rc[kph]), L(F1[-1], rc[-1])
    rows.append([h['time'], lph, ltop, L(F3[k], rc[kph]), L(Fc[k], rc[kph]), L(F3t, rc[kph]), L(Fct, rc[kph])])
    for nm, m in (('F1ph', F1[kph]), ('F1top', F1[-1]), ('F3ph', F3[k]), ('F3top', F3t), ('Fcph', Fc[k]), ('Fctop', Fct), ('T4', T4)): maps[nm].append(m.astype(np.float32))
    Lg.append('%s t %.1f i0 %d R_ph %.4e (k %d) tau_bottom_min %.0f E/aT^4(R_ph) %.4f' % (os.path.basename(f), h['time'], i0, rc[kph], kph, tau[i0].min(), np.median(En[kph]/(AR*T[kph]**4))))
    print(Lg[-1], flush=True)
R = np.array(rows); t = R[:, 0]; M = {k: np.array(v, float) for k, v in maps.items()}
def drms(y): p = np.polyfit(t, y, 1); return np.std(y/np.polyval(p, t) - 1)
names = ['Lcode_ph', 'Lcode_top', 'L3D_ph', 'LCOL_ph', 'L3D_top', 'LCOL_top']
Lg.append('t[s] ' + ' '.join(names) + '  [Lsun; *_top of the formal solution = 4 pi R_ph^2 <F_outer face> (plane-parallel stack)]')
Lg += ['%.1f ' % r[0] + ' '.join('%.5e' % x for x in r[1:]) for r in R]
rm = {n: drms(R[:, i+1]) for i, n in enumerate(names)}
Lg.append('detrended rms %: ' + ' '.join('%s %.3f' % (n, 100*v) for n, v in rm.items()))
Lg.append('RATIOS code_top/COL_top %.2f code_top/3D_top %.2f 3D_top/COL_top %.2f | code_ph/COL_ph %.2f code_ph/3D_ph %.2f 3D_ph/COL_ph %.2f | mean code/COL %.3f'
          % (rm['Lcode_top']/rm['LCOL_top'], rm['Lcode_top']/rm['L3D_top'], rm['L3D_top']/rm['LCOL_top'], rm['Lcode_ph']/rm['LCOL_ph'],
             rm['Lcode_ph']/rm['L3D_ph'], rm['L3D_ph']/rm['LCOL_ph'], R[:, 2].mean()/R[:, 6].mean()))
l1 = corrlen(M['Fctop'][-1]); n = M['T4'].shape[1]
Lg.append('block statistics (block s cells; temporal = mean over blocks of the detrended rms of the block sum; spatial = mean over dumps of the block-to-block rms; scaled = temporal*s/l1, l1 = %d cells)' % l1)
for nm in M:
    for s_ in [1, 2, 4, 8, 16, 32, 64, 128, 256]:
        if s_ > n: break
        m_ = n//s_; B = M[nm][:, :m_*s_, :m_*s_].reshape(len(t), m_, s_, m_, s_).sum(axis=(2, 4))
        tem = np.mean([drms(B[:, p, q]) for p in range(m_) for q in range(m_)]); spa = np.mean(B.std((1, 2))/B.mean((1, 2)))
        Lg.append('%-6s block %3d: temporal %.4f spatial %.4f scaled %.4f' % (nm, s_, tem, spa, tem*s_/l1))
os.makedirs(a.out, exist_ok=True); open(os.path.join(a.out, 'mms_tsformal.txt'), 'w').write('\n'.join(Lg) + '\n')
np.savez_compressed(os.path.join(a.out, 'mms_tsformal.npz'), L=R, **{k: v.astype(np.float32) for k, v in M.items()})
print('\n'.join(Lg[-80:]))
