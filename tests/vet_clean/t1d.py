"""Exact time-dependent light at the top of a spherical star, gas at rest: along straight
lines of a few hundred impact parameters p, I(p, t) = int S(r, t - s/c) d(1 - e^-tau) with
the light delay s/c of every point (transfer1d.py: the steady light at every shell).

Star(t, f, lnchi, lns): times (n), cell faces (nr + 1), ln chi, ln S of the cells
(n, nr); both linear in r between the centres and in t between the times; before t[0]
the state of t[0].  s.lum(t): 4 pi R^2 c H at the outer face, S in the units of J = E.

python3 t1d.py: the checks against known answers."""
import numpy as np

C = 2.99792458e10


class Star:
    def __init__(self, t, f, lnchi, lns, nsub=8, taumax=40.0, ncore=300):
        """nsub points per cell; lines start at the depth taumax, their light there S"""
        f, c = np.asarray(f), 0.5*(np.asarray(f)[1:] + np.asarray(f)[:-1])
        x = np.concatenate([np.linspace(f[i], f[i+1], nsub + 1)[:-1]
                            for i in range(len(c))] + [f[-1:]])
        self.t = np.asarray(t)
        k, s = (self._fine(np.asarray(a), c, x) for a in (lnchi, lns))
        chi = np.exp(k).min(0)
        tau = np.append(np.cumsum((0.5*(chi[1:] + chi[:-1])*np.diff(x))[::-1])[::-1], 0.0)
        i0 = max(np.searchsorted(-tau, -taumax) - 1, 0)
        self.r, self.k, self.s = x[i0:], k[:, i0:], s[:, i0:]
        mu = np.linspace(0.0, 1.0, ncore + 1)[1:]
        self.p = np.unique(np.concatenate([self.r[0]*np.sqrt(1.0 - mu**2), self.r[:-1]]))

    @staticmethod
    def _fine(a, c, x):
        y = np.array([np.interp(x, c, q) for q in a])
        m = x > c[-1]                                # (the outer half cell)
        y[:, m] = a[:, -1:] + (a[:, -1:] - a[:, -2:-1])/(c[-1] - c[-2])*(x[m] - c[-1])
        return y

    def _at(self, i, t):                             # chi, S of radius i at the times t
        q = self.t
        u = np.clip(t, q[0], q[-1])
        j = np.clip(np.searchsorted(q, u, side='right') - 1, 0, len(q) - 2)
        w = (u - q[j])/(q[j+1] - q[j])
        return tuple(np.exp((1.0 - w)*a[j, i] + w*a[j+1, i]) for a in (self.k, self.s))

    def lum(self, t):
        r, p = self.r, self.p
        n = len(r)
        z = np.sqrt(np.maximum(r[None, :]**2 - p[:, None]**2, 0.0))
        lo, core = np.searchsorted(r, p*(1.0 - 1e-13)), p < r[0]
        self._i, self._tau = np.zeros(len(p)), np.zeros(len(p))

        def seg(ia, ib, da, db, on):                 # (S linear in depth over a segment)
            (ka, sa), (kb, sb) = self._at(ia, t - da/C), self._at(ib, t - db/C)
            d = np.where(on, 0.5*(ka + kb)*(db - da), 0.0)
            e = -np.expm1(-d)
            w = np.where(d > 1e-3, 1.0 - e/np.where(d > 0, d, 1.0), d/2 - d*d/6 + d**3/24)
            self._i += np.where(on, np.exp(-self._tau)*(sa*w + sb*(e - w)), 0.0)
            self._tau += d
        for i in range(n - 1, 0, -1):                # the near side inwards
            seg(i, i - 1, z[:, -1] - z[:, i], z[:, -1] - z[:, i-1], lo <= i - 1)
        sc = self._at(0, t - (z[:, -1] - z[:, 0])/C)[1]
        self._i += np.where(core, np.exp(-self._tau)*sc, 0.0)
        for i in range(n - 1):                       # the far side outwards
            seg(i, i + 1, z[:, -1] + z[:, i], z[:, -1] + z[:, i+1], (lo <= i) & ~core)
        x = np.append(p, r[-1])
        y = np.append(self._i, 0.0)*x                # mu dmu = p dp/R^2
        return 2.0*np.pi*C*(0.5*(y[1:] + y[:-1])*np.diff(x)).sum()


def check_edge(n):
    """a sphere of S = 1, opaque out to 2 of 3 radii, empty outside: L = pi R^2 c"""
    f = np.linspace(1.0, 3.0, n + 1)*1e12
    c = 0.5*(f[1:] + f[:-1])
    k = np.log(np.where(c < 2e12, 1e-9, 1e-22))
    return Star([0.0, 1.0], f, [k, k], np.zeros((2, n))).lum(0.0)/(np.pi*C*4e24) - 1.0


def check_delay(n, t=800.0, t0=1e3, chi=1e-16):
    """thin gas with S = e^(t/t0) around a core of the same S: every line's
    delayed integral in closed form"""
    f, q = np.linspace(1.0, 3.0, n + 1)*1e12, np.linspace(0.0, t0, 41)
    s = Star(q, f, np.full((41, n), np.log(chi)), q[:, None]/t0 + np.zeros((41, n)))
    p = (np.arange(40000) + 0.5)/40000*3e12
    z, zc = np.sqrt(9e24 - p**2), np.sqrt(np.maximum(1e24 - p**2, 0.0))
    hit = p < 1e12
    path = np.where(hit, z - zc, 2.0*z)
    i = chi*t0*C*np.exp(t/t0)*(-np.expm1(-path/C/t0))
    i += np.where(hit, np.exp((t - (z - zc)/C)/t0)*np.exp(-chi*path), 0.0)
    return s.lum(t)/(2.0*np.pi*C*(i*p).sum()*(3e12/40000)) - 1.0


if __name__ == '__main__':
    e = [check_edge(n) for n in (100, 200, 400)]
    d = [check_delay(n) for n in (50, 100)]
    print('opaque edge, L error at 100, 200, 400 cells:', ' '.join('%.2e' % q for q in e))
    print('light delay, L error at 50, 100 cells:', ' '.join('%.2e' % q for q in d))
    ok = abs(e[-1]) < 5e-3 and abs(e[0]/e[1]) > 1.8 and max(map(abs, d)) < 1e-3
    print('PASS' if ok else 'FAIL')
    raise SystemExit(0 if ok else 1)
