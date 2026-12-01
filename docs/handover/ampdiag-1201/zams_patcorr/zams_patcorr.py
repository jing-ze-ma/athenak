#!/usr/bin/env python3
"""AMPDIAG zams_patcorr (Jing-Ze Ma with Claude Opus 5.5, 12-01): photospheric flux pattern statistics from hydro_w dumps.
Per dump: T = (gamma-1) mu m_u eint/(k rho) (ideal gas), chi = kappa_R rho (Rosseland table incl. e-scattering, AthenaK
table format '# grid: nT nD lTmin dlT lDmin dlD', T slowest), LTE column formal solution (as lcrt.py) -> emergent F per
(phi,theta) column.  Outputs: (1) spatial rms, 1/e correlation length per dump; (2) pattern correlation matrix between dumps;
(3) per-column temporal rms and block-sum rms vs block size (rms*sqrt(A/A_patch)).
Usage: python3 zams_patcorr.py --vett <athenak>/tests/vet_clean --table ROSS.txt --mu 0.6220 --gamma 1.6666667 OUTDIR dump1.bin dump2.bin ...
Writes OUTDIR/zams_patcorr.txt and OUTDIR/zams_patcorr.npz (F maps float32)."""
import sys, argparse, numpy as np
ap = argparse.ArgumentParser(); ap.add_argument('--vett', required=True); ap.add_argument('--table', required=True)
ap.add_argument('--mu', type=float, required=True); ap.add_argument('--gamma', type=float, default=5.0/3.0)
ap.add_argument('out'); ap.add_argument('dumps', nargs='+'); a = ap.parse_args()
sys.path.insert(0, a.vett); import vett
SIG = 5.670374419e-5
X, W = np.polynomial.legendre.leggauss(3); MUS = np.concatenate([[1.0], (X + 1)/2]); WTS = np.concatenate([[0.0], W/2])
def formal(chi, S, dr, r):
    """chi, S (ncol, nr) inner->outer; dr, r (nr,). Returns I (nmu, ncol), F (ncol), r_eff^2 (ncol), tau_bottom (ncol)."""
    chi, S = chi[:, ::-1], S[:, ::-1]; dr, r = dr[::-1], r[::-1]                       # top -> down
    dt = chi*dr; tc = np.cumsum(dt, 1) - 0.5*dt                                         # tau at cell centroids from the outer face
    rm = (0.5*(r[1:] + r[:-1]))**2; I = []; F = 0; R = 0; Rw = 0
    for mu, w in zip(MUS, WTS):
        t = tc/mu; D = np.diff(t, axis=1); e = np.exp(-D); ta = np.exp(-t[:, :-1])
        g = np.where(D > 1e-4, (1 - e*(1 + D))/np.maximum(D, 1e-300), D/2 - D*D/3)
        c = ta*(S[:, :-1]*(1 - e) + (S[:, 1:] - S[:, :-1])*g)                           # interval contributions
        c0 = S[:, 0]*(1 - np.exp(-t[:, 0])); cb = S[:, -1]*np.exp(-t[:, -1])
        Ii = c0 + c.sum(1) + cb; I.append(Ii)
        if w > 0:
            F = F + 2*np.pi*w*mu*Ii; Rw = Rw + w*mu*Ii
            R = R + w*mu*(c0*r[0]**2 + (c*rm).sum(1) + cb*r[-1]**2)
    return np.array(I), F, R/Rw, tc[:, -1] + 0.5*dt[:, -1]

from scipy.interpolate import RegularGridInterpolator as RGI
H = [l for l in open(a.table) if l.startswith('#')]; i = [j for j, l in enumerate(H) if 'grid: nT' in l][0]
nT, nD, T0, dT, D0, dD = [float(x) for x in H[i+1][1:].split()]; nT, nD = int(nT), int(nD)
K = RGI((T0+dT*np.arange(nT), D0+dD*np.arange(nD)),
        np.array([float(l) for l in open(a.table) if not l.startswith('#')]).reshape(nT, nD), bounds_error=False, fill_value=None)
MUK = 1.66053907e-24/1.380649e-16
ts, Fs, L = [], [], []
for f in sorted(a.dumps):
    h = vett.read_bin(f); rho = h['dens']; nph, nth, nr = rho.shape; T = (a.gamma-1)*a.mu*MUK*h['eint']/rho
    lT = np.clip(np.log10(T), T0, T0+dT*(nT-1)); lD = np.clip(np.log10(rho), D0, D0+dD*(nD-1))
    chi = 10**K(np.stack([lT.ravel(), lD.ravel()], -1)).reshape(rho.shape)*rho
    rf = h['_x1f']; rc = 0.5*(rf[1:]+rf[:-1])
    I, F, r2, tb = formal(chi.reshape(-1, nr), (SIG*T**4/np.pi).reshape(-1, nr), np.diff(rf), rc)
    ts.append(h['time']); Fs.append(F.reshape(nph, nth)); L.append('%s t %.1f tau_bottom_min %.3g' % (f, h['time'], tb.min()))
ts = np.array(ts); Fs = np.array(Fs); M = [x/x.mean() - 1 for x in Fs]
def corrlen(c):
    A = np.real(np.fft.ifft2(abs(np.fft.fft2(c))**2)); A /= A[0, 0]; return max(int(np.argmax(A[0] < np.exp(-1))), 1)
L.append('t[d] spatial_rms corr_len_cells')
for t, m in zip(ts, M): L.append('%.4f %.4f %d' % (t/86400, m.std(), corrlen(m)))
L.append('pattern correlation matrix (rows/cols = dumps in time order)')
for i in range(len(M)): L.append(' '.join('%5.2f' % np.corrcoef(M[i].ravel(), M[j].ravel())[0, 1] for j in range(len(M))))
def rms(y): p = np.polyfit(ts, y, 1); return np.std(y/np.polyval(p, ts) - 1)
l1 = corrlen(M[-1]); col = np.mean([[rms(Fs[:, p, q]) for q in range(Fs.shape[2])] for p in range(Fs.shape[1])])
L.append('per-column temporal rms (linear detrend) %.4f; patch = %d cells' % (col, l1))
n = min(Fs.shape[1:])
for s in [1, 2, 4, 8, 16, 32, 64, 128, 256]:
    if s > n: break
    m = n//s; B = Fs[:, :m*s, :m*s].reshape(len(ts), m, s, m, s).sum(axis=(2, 4))
    r = np.mean([rms(B[:, p, q]) for p in range(m) for q in range(m)]); L.append('block %3d: rms %.4f scaled %.4f' % (s, r, r*s/l1))
import os; os.makedirs(a.out, exist_ok=True); open(os.path.join(a.out, 'zams_patcorr.txt'), 'w').write('\n'.join(L) + '\n')
np.savez_compressed(os.path.join(a.out, 'zams_patcorr.npz'), t=ts, F=Fs.astype(np.float32)); print('\n'.join(L[-30:]))
