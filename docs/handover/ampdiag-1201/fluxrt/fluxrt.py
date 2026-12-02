#!/usr/bin/env python3
"""FLUXRT (Jing-Ze Ma with Claude Opus 5.5, 12-02): which reference sets code/formal = 0.55-0.64?
Same T field, same opacity lookup as mms_tsformal (bilinear in log T, log rho of log kappa = the code's VetTableOpacities,
same edge clamp), LTE formal solution at the R_ph layer and top face, with different radial optical-depth forms between
cell centres q (upwind) and k:
  ari : dtau = 0.5 (chi_q + chi_k) d/mu                 (mms_tsformal; the code's own rays use this / per-cell slabs)
  har : dtau = (h_q + h_k)/(h_q/chi_q + h_k/chi_k) d/mu (the code's x1 FaceChi harmonic form, h = cell widths)
  sub : NSUB sub-steps, ln chi and ln S linear in r between the centres (resolved log-linear sub-cell profile)
  scat: ari with S = J + eps (B - J), J = c E/4pi of the code, eps = min(kappa_P/kappa_R, 1) (the code's vet_scatter 'ma'
        ray source, sc_source.cpp); needs --ptable and the rad dump; column only
3-D = Fourier-shift short characteristics (non-diffusive), COL = no lateral shift. Writes one txt row per dump.
Usage: python3 fluxrt.py --vett V --table ROSS [--ptable PLANCK] [--mu M --gamma G | --trad] [--radid vet] OUT.txt dumps..."""
import sys, os, re, argparse, numpy as np, scipy.fft as sf
ap = argparse.ArgumentParser(); ap.add_argument('--vett', required=True); ap.add_argument('--table', required=True)
ap.add_argument('--ptable', default=None); ap.add_argument('--mu', type=float); ap.add_argument('--gamma', type=float, default=5/3)
ap.add_argument('--trad', action='store_true'); ap.add_argument('--radid', default='vet'); ap.add_argument('--wedge', type=float, default=0.3490658504)
ap.add_argument('--nmu', type=int, default=6); ap.add_argument('--nphi', type=int, default=16); ap.add_argument('--nsub', type=int, default=8)
ap.add_argument('--threads', type=int, default=8); ap.add_argument('--modes3d', default='ari,har,sub')
ap.add_argument('out'); ap.add_argument('dumps', nargs='+'); a = ap.parse_args()
sys.path.insert(0, a.vett); import vett
SIG, AR, CL, MUK, W = 5.670374419e-5, 7.565723e-15, 2.99792458e10, 1.66053907e-24/1.380649e-16, a.threads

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
def kappa(KT, rho, T):
    t, t0, dt, d0, dd = KT; x = np.clip((np.log10(T) - t0)/dt, 0, t.shape[0] - 1.000001); y = np.clip((np.log10(rho) - d0)/dd, 0, t.shape[1] - 1.000001)
    i, j = x.astype(int), y.astype(int); fx, fy = x - i, y - j
    return 10**((1-fx)*(1-fy)*t[i, j] + fx*(1-fy)*t[i+1, j] + (1-fx)*fy*t[i, j+1] + fx*fy*t[i+1, j+1])
KR = table(a.table); KP = table(a.ptable) if a.ptable else None

def lin(I0, S0, S1, D):
    e = np.exp(-D); a_ = np.where(D > 1e-4, (1 - e)/np.maximum(D, 1e-12), 1 - D/2 + D*D/6)
    return I0*e + S1*(1 - a_) + S0*(a_ - e)

def step(I, cu, su, ck, sk, d, hu, hk, mu, mode):
    if mode == 'har': return lin(I, su, sk, (hu + hk)/(hu/cu + hk/ck)*d/mu)
    if mode != 'sub': return lin(I, su, sk, 0.5*(cu + ck)*d/mu)
    lc, ls = np.log(cu), np.log(su); dc, ds = np.log(ck) - lc, np.log(sk) - ls; n = a.nsub
    for m in range(n):
        f0, f1 = m/n, (m + 1)/n; c0, c1 = np.exp(lc + f0*dc), np.exp(lc + f1*dc)
        I = lin(I, np.exp(ls + f0*ds), np.exp(ls + f1*ds), 0.5*(c0 + c1)*d/(n*mu))
    return I

def formal(chi, S, rf, dth, lateral, mode):
    """returns Fz at cell centres (nr, n2, n3) and F at the outer face"""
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
                    I = step(I, cu, su, chi[k], S[k], d, dr[q], dr[k], mu, mode); Fz[k] += (fac if up else -fac)*I
                if up: Ft += fac*lin(I, S[-1], S[-1], chi[-1]*0.5*dr[-1]/mu)
    return Fz, Ft

pc = lambda x: np.percentile(x, [5, 50, 95])
out = open(a.out, 'w')
for f in sorted(a.dumps):
    h = vett.read_bin(f); fr = re.sub(r'\.hydro_w\.', '.%s.' % a.radid, f)
    tr = lambda x: np.ascontiguousarray(np.transpose(x, (2, 1, 0)))
    rho = tr(h['dens']); g = vett.read_bin(fr)
    en = [n for n in g['_names'] if n.endswith('_e')][0]; fn = [n for n in g['_names'] if n.endswith('_f1')][0]; En, F1 = tr(g[en]), tr(g[fn])
    T = (En/AR)**0.25 if a.trad else (a.gamma - 1)*a.mu*MUK*tr(h['eint'])/rho
    rf = h['_x1f']; rc = 0.5*(rf[1:] + rf[:-1]); nr, n2, n3 = rho.shape; dth = a.wedge/n2
    chi = kappa(KR, rho, T)*rho; dz = np.diff(rf)[:, None, None]; tau = np.cumsum((chi*dz)[::-1], 0)[::-1]; tc = tau - 0.5*chi*dz
    i0 = int(np.nonzero(tau.min((1, 2)) >= 1000)[0].max()); kph = int(np.argmin(abs(np.median(tc, (1, 2)) - 2/3)))
    s = slice(i0, nr); B = SIG*T[s]**4/np.pi; k = kph - i0; Lf = lambda F, r: 4*np.pi*r**2*F.mean()/3.828e33
    row = {'t': h['time'], 'code_ph': Lf(F1[kph], rc[kph]), 'code_top': Lf(F1[-1], rc[-1])}
    # diagnostics at the R_ph layer: cell dtau, |dln chi| of the faces kph-1/2, kph+1/2, harmonic/arithmetic, E/aT^4, eps
    dl = np.abs(np.log(chi[kph+1]/chi[kph])); dlm = np.abs(np.log(chi[kph]/chi[kph-1]))
    d1 = np.concatenate([dl.ravel(), dlm.ravel()])
    row.update({'dtau_cell_p50': np.median(chi[kph]*dz[kph]), 'dlnchi_p50': np.median(d1), 'dlnchi_p95': np.percentile(d1, 95),
                'h_over_a_p50': np.median(4*np.exp(d1)/(1 + np.exp(d1))**2), 'EaT4_p05': pc(En[kph]/(AR*T[kph]**4))[0],
                'EaT4_p95': pc(En[kph]/(AR*T[kph]**4))[2]})
    for mode in ('ari', 'har', 'sub'):
        Fc, Fct = formal(chi[s], B, rf[i0:], dth, False, mode); row['COL_%s_ph' % mode] = Lf(Fc[k], rc[kph]); row['COL_%s_top' % mode] = Lf(Fct, rc[kph])
        if mode in a.modes3d.split(','):
            F3, F3t = formal(chi[s], B, rf[i0:], dth, True, mode); row['3D_%s_ph' % mode] = Lf(F3[k], rc[kph]); row['3D_%s_top' % mode] = Lf(F3t, rc[kph])
    if KP is not None:
        eps = np.minimum(kappa(KP, rho, T)/kappa(KR, rho, T), 1.0); Sj = B + (1 - eps[s])*(CL*En[s]/(4*np.pi) - B)
        Fc, Fct = formal(chi[s], np.maximum(Sj, 1e-300), rf[i0:], dth, False, 'ari'); row['COL_scat_ph'] = Lf(Fc[k], rc[kph]); row['COL_scat_top'] = Lf(Fct, rc[kph])
        e3 = eps[max(kph-20, 0):kph+20]; row.update({'eps_min': e3.min(), 'eps_frac_lt1': np.mean(e3 < 1)})
    if f == sorted(a.dumps)[0]: out.write('# ' + ' '.join(row) + '\n')
    out.write(' '.join('%.6e' % v for v in row.values()) + '\n'); out.flush(); print(os.path.basename(f), row, flush=True)
