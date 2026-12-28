"""The two data files of the spherical-polar star deck from one column of make_star_ic.py:

    python3 star3d_files.py out/ic_bsg_own.txt specs/bsg_own.yaml ../../inputs/stars/star3d_data

bsg_ic.txt       r rho eint F_r E T F_MLT/F   (star_ic_file, star_ic_cols = 5)
bsg_profile.txt  r T rho M kappa F_r          (star_ic_profile_file), up to rho = 1e-14 g/cm3

F_r is the flux that radiation carries.  M(r) is the mass M of the spec less the gas above r (the
column's gravity is that of the point mass M).  Rows are thinned: spacing <= 3e9 cm, and
every row where a column changes by more than 0.002 dex.
"""
import os
import sys

import numpy as np

from icstd import spec as SP
from icstd import tables as TB
from icstd.micro import G_CODE, read_ross
from scipy.interpolate import RectBivariateSpline


def thin(q, cols, dr=3.0e9, dex=2.0e-3):
    """rows to keep: from a kept row on, the last one that is still within dr and dex"""
    lg = np.log10(np.maximum(np.abs(q[:, cols]), 1.0e-300))
    keep = [0]
    while keep[-1] < len(q) - 1:
        a = b = keep[-1]
        while b + 1 < len(q) and q[b + 1, 0] - q[a, 0] <= dr and \
                np.abs(lg[b + 1] - lg[a]).max() <= dex:
            b += 1
        keep.append(max(b, a + 1))
    return q[keep]


def main():
    col, spec, out = sys.argv[1:4]
    s = SP.load(spec)
    st = SP.resolve_star(s)[0]
    q = np.loadtxt(col)
    r, rho, temp = q[:, 0], q[:, 1], q[:, 5]
    tab = s['opacity']['rosseland']
    ty, tx, kv = read_ross(tab, s['opacity']['ld_ext'])
    kap = 10.0**RectBivariateSpline(ty, tx, kv, kx=1, ky=1).ev(np.log10(temp),
                                                               np.log10(rho))
    f = 4.0*np.pi*r**2*rho
    dm = np.append(0.5*(f[1:] + f[:-1])*np.diff(r), 0.0)
    mass = st['GM']/G_CODE - np.cumsum(dm[::-1])[::-1]
    c, z = s['composition'], s['mlt']['alpha']
    head = ('blue supergiant made with tools/ic_star (specs/%s, mode global): M %g Msun, '
            'L %.5e erg/s, R %.5e cm (tau_R = 2/3), Teff %.1f K,\n'
            'X %g Y %g Z %g; %s; gas: perfect, mu %g, and radiation; '
            'opacity %s (md5 %s).\n'
            'Integrated from the surface inwards; no stellar evolution model or other star '
            'was used.\n'
            % (os.path.basename(spec), float(s['star']['M']), st['L'], st['R'], st['Teff'],
               c['X'], c['Y'], c['Z'], 'mixing length %g H_P' % z if z else
               'light carries all of L (no mixing-length flux)', s['eos']['ideal_mu'], os.path.basename(tab),
               TB.md5(tab)))
    note = ('%d of %d rows of the column (spacing <= 3e9 cm, every row where a column '
            'changes by > 0.002 dex)\n')
    a = thin(q, [1, 2, 3, 4, 5])
    np.savetxt(os.path.join(out, 'bsg_ic.txt'), a, fmt=['%.10e']*6 + ['%.6e'],
               header=head + note % (len(a), len(q)) +
               'r[cm] rho eint F_r(radiation) E | T[K] F_MLT/F')
    p = np.stack([r, temp, rho, mass, kap, q[:, 3]], axis=1)[rho >= 1.0e-14]
    b = thin(p, [1, 2, 3, 4, 5])
    np.savetxt(os.path.join(out, 'bsg_profile.txt'), b, fmt='%.12e',
               header=head + note % (len(b), len(p)) +
               'r[cm] T[K] rho[g/cc] M[g] kappa_R[cm2/g] F_r(radiation)[erg/cm2/s]')
    for nm, x, y in (('bsg_ic.txt', a, q), ('bsg_profile.txt', b, p)):
        e = max(np.abs(np.interp(y[:, 0], x[:, 0], x[:, k])/y[:, k] - 1.0).max()
                for k in (range(1, 6)))
        print('%s: %d rows, linear interpolation reproduces the column to %.1e, md5 %s'
              % (nm, len(x), e, TB.md5(os.path.join(out, nm))))


if __name__ == '__main__':
    main()
