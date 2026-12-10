#!/usr/bin/env python3
"""Lateral radiation force against the energy flux, and lateral motion, per shell
(PHOTFORCE, F6: lateral face pressure by depth).  Reads only.

  python3 lat_pair.py RUN.hydro_w.N.bin RUN.vet.M.bin --vett DIR [--table F] [--grid F]

Both dumps of the same cycle; --vett, --table, --grid as lat_chi.py (same directory).
Cells: |F'|/(c E) < closure_w_c0 in the cell and its lateral neighbours (w ~ 0).  Per
direction (theta, phi), weight chi, F' and Phi' = vet_f, vet_phi less 4/3 v E:
  slope = sum chi F'.Phi' / sum chi Phi'^2,  rms = |F' - Phi'| / |Phi'|.
KE: mean rho (v_theta^2 + v_phi^2)/2 of the shell; short: its share at lateral wavelengths
of at most 4 cells.  Last lines: sums over tau 0.3-30.
"""
import argparse
import os
import sys

import numpy as np

import lat_chi as lc


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    for a in ('dump', 'vet', '--vett', '--table', '--grid'):
        ap.add_argument(a, **({'required': True} if a == '--vett' else {}))
    a = ap.parse_args()
    h, deck, tab, rf, f, tu, du, ku, gm1 = lc.load(a)
    import vett
    x = vett.read_bin(a.vet)
    if x['cycle'] != h['cycle']:
        sys.exit('FATAL: cycles %d and %d' % (h['cycle'], x['cycle']))
    rv = deck.get('rad_vet') or deck['rad_m1']
    c, c0 = float(rv['c_light']), float(rv.get('closure_w_c0', 0.3))
    print('%s cycle %d time %.6e; face_opacity_x1 %s, face_pressure_lat %s' % (
        os.path.basename(a.dump), h['cycle'], h['time'],
        rv.get('face_opacity_x1', 'harmonic'), rv.get('face_pressure_lat', 'mean')))
    n1 = len(rf) - 1
    cm, res = np.zeros(n1), np.zeros((n1, 8))
    for i in range(n1):
        s = np.s_[::f[i], ::f[i], i]
        d = h['dens'][s].astype(float)
        chi = d*ku*lc.kappa(tab, gm1*h['eint'][s]/d*tu, d*du)
        cm[i] = chi.mean()
        e = x['vet_e'][s].astype(float)
        v = [h[q][s].astype(float) for q in ('velx', 'vely', 'velz')]
        fc = [x['vet_f%d' % q][s] - 4/3*v[q - 1]*e for q in (1, 2, 3)]
        ok = np.sqrt(sum(q*q for q in fc)) < c0*c*e
        ok = np.all([ok] + [np.roll(ok, q, p) for p in (0, 1) for q in (1, -1)], axis=0)
        for n in (2, 3):
            ph = x['vet_phi%d' % n][s] - 4/3*v[n - 1]*e
            w = chi*ok
            p2 = max((w*ph*ph).sum(), 1e-300)
            res[i, 2*n - 4] = (w*fc[n - 1]*ph).sum()/p2
            res[i, 2*n - 3] = np.sqrt((w*(fc[n - 1] - ph)**2).sum()/p2)
        res[i, 4] = ok.mean()
        res[i, 5] = .5*(d*(v[1]**2 + v[2]**2)).mean()
        k = np.maximum(*np.abs(np.meshgrid(*[np.fft.fftfreq(q) for q in d.shape],
                                           indexing='ij')))
        pw = sum(np.abs(np.fft.fft2(np.sqrt(d)*q))**2 for q in v[1:])
        res[i, 6] = pw[k >= .25].sum()/max(pw.sum(), 1e-300)
    dr = np.diff(rf)
    tau = np.cumsum((cm*dr)[::-1])[::-1]
    print('shell tau share | theta slope rms | phi slope rms | KE short')
    for i in np.where((tau > .3) & (tau < 100))[0]:
        print('%4d %8.3g %.2f | %.4f %.4f | %.4f %.4f | %.3e %.4f' % (
            i, tau[i], res[i, 4], *res[i, :4], *res[i, 5:7]))
    s = (tau > .3) & (tau < 30)
    m = res[s, 5]*dr[s]*rf[:-1][s]**2
    print('tau 0.3-30: lateral KE (per steradian) %.6e, short share %.4f' %
          (m.sum(), (m*res[s, 6]).sum()/m.sum()))
    for lo, hi in ((3, 30), (30, 100)):
        s = (tau > lo) & (tau < hi)
        print('tau %d-%d: median rms theta %.4f phi %.4f; slopes %.4f..%.4f' % (
            lo, hi, *np.median(res[s][:, (1, 3)], 0), res[s][:, (0, 2)].min(),
            res[s][:, (0, 2)].max()))


if __name__ == '__main__':
    main()
