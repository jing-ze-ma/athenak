# out - in = 4 pi chi Vs (Smean - J), Vs = the lines' own volume of the cell: taken from one opacity, used at the others (double)
import numpy as np
from acc import read, T
def case(nm):
    f = open('%s/in/%s' % (T, nm), 'rb'); n1, n2, n3, _ = np.fromfile(f, np.int32, 4); np.fromfile(f, float, 4+n1+1); chi, S = np.fromfile(f, float, 2*n1*n2*n3).reshape(2, n3, n2, n1)
    U, L = read('%s/out/n0x_%s' % (T, nm)); M = read('%s/out/n9x_%s' % (T, nm))[0][0]
    F2 = np.roll(U[9], 1, 1) - U[8]; F3 = np.roll(U[11], 1, 0) - U[10]
    return np.diff(L, axis=-1) + np.roll(F2, -1, 1) - F2 + np.roll(F3, -1, 0) - F3, chi*(M - U[0]), np.abs(L).max(), np.sqrt(((M-S)**2).mean())/S.mean()
for a, bs in (('dif_wedger_1', ('dif_wedger_10', 'dif_wedget_1', 'dif_wedget_100', 'dif_wedgep_100')), ('dif_slab_1', ('dif_slab_10', 'dif_slab_1000'))):
    d, x, _, _ = case(a); V = d/x; ok = np.abs(x) > 1e-6*np.abs(x).max()
    for b in bs:
        d, x, s, r = case(b); print(a, '->', b, 'max |out - in - chi Vs (Smean - J)| / largest face flux %.1e ; rms Smean/S - 1 %.1e' % (np.abs(d - V*x)[ok].max()/s, r))
