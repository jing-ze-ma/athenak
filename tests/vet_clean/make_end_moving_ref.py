"""the exact light of end_moving (ref/end_moving.txt): a uniform slab TAU deep that scatters evenly in
the gas's frame and moves at beta = v/c along its axis, light E = 1 of a bath at rest below, nothing
above, steady.  Along each of 2 x 16 Gauss directions the light through sources that are linear between
the nodes, exact in beta: chi = D chi0, S = J0/D^4, D = gamma (1 - beta mu), J0 = 1/2 int D^2 I dmu, one
linear solve for J0; on N and 2 N intervals, extrapolated (second order).
python3 make_end_moving_ref.py > ref/end_moving.txt"""
import numpy as np

TAU, CELLS = 4.0, 32


def light(b, n):
    """E of the cells, F/c at the two ends"""
    x, w = np.polynomial.legendre.leggauss(16)
    s = np.tanh(2.0*np.linspace(-1.0, 1.0, n + 1))
    z = TAU*(1.0 + s/s[-1])/2.0
    z[0], z[-1] = 0.0, TAU
    m, ia = n + 1, np.arange(n)
    a, r0 = np.zeros((m, m)), np.zeros(m)
    le, re, lf, rf = a.copy(), r0.copy(), a.copy(), r0.copy()
    for u, wu in zip(np.r_[(x + 1)/2, -(x + 1)/2], np.r_[w, w]/4.0):
        dop = (1.0 - b*u)/np.sqrt(1.0 - b*b)
        t = dop*np.diff(z)/abs(u)
        e, p = np.exp(-t), -np.expm1(-t)
        q = np.where(t > 1e-3, 1.0 - p/t, t/2.0 - t*t/6.0)   # (the source at the way's end)
        c, r, g = np.zeros((m, m)), np.zeros(m), dop**-4
        if u > 0:
            r[0] = 1.0
        for i in (ia if u > 0 else ia[::-1]):
            f, h = (i, i + 1) if u > 0 else (i + 1, i)
            c[h] = c[f]*e[i]
            c[h, f] += (p[i] - q[i])*g
            c[h, h] += q[i]*g
            r[h] = r[f]*e[i]
        a, r0 = a + wu*dop**2*c, r0 + wu*dop**2*r
        le, re, lf, rf = le + wu*c, re + wu*r, lf + wu*u*c, rf + wu*u*r
    j = np.linalg.solve(np.eye(m) - a, r0)
    e, f = le@j + re, lf@j + rf
    s = np.r_[0.0, np.cumsum(0.5*(e[1:] + e[:-1])*np.diff(z))]
    return np.r_[np.diff(np.interp(np.linspace(0.0, TAU, CELLS + 1), z, s))*CELLS/TAU, f[0], f[-1]]


if __name__ == '__main__':
    print('# make_end_moving_ref.py: beta, E of %d cells, F/c at the low and high end' % CELLS)
    for b in (0.005, -0.005):
        # (nodes on the cells' faces are not needed: the means are of the integral)
        y, z = light(b, 480), light(b, 960)
        print('%g ' % b + ' '.join('%.7f' % v for v in z + (z - y)/3.0))
