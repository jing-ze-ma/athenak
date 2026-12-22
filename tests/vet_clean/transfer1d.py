"""Exact steady light of a spherical shell (r0 .. r1) for the flux tests: absorption
chi(r) S(r) and isotropic scattering, gas moving at v_r = beta c, all orders in beta
(lab frame: chi Gamma, S Gamma^-4, Gamma = gamma (1 - mu beta))."""
import numpy as np


def rays(r, chi, src, beta=0.0, inner=None, ncore=400):
    """the light along straight lines (impact parameters p: ncore inside r[0], one per
    radius outside), second order in the grid r: J, H, K and the momentum G and energy
    Q the gas takes per volume and c (chi Gamma I - j over the directions) at the radii.
    src: the comoving source at the radii; inner(mu): the light that enters at r[0]"""
    n = len(r)
    mc = np.linspace(0.0, 1.0, ncore)
    p = np.concatenate([r[0]*np.sqrt(1.0 - mc[::-1]**2), r[1:]])
    gam = 1.0/np.sqrt(1.0 - beta**2)
    im, ip, mus = [None]*n, [None]*n, [None]*n
    for i in range(n):                               # (the lines that reach radius i)
        k = ncore + i
        mus[i] = np.sqrt(np.maximum(1.0 - (p[:k]/r[i])**2, 0.0))

    def step(i0, i1, k, inten, sg):                  # (from radius i0 to i1)
        m0, m1 = mus[i0][:k], mus[i1][:k]
        ds = np.abs(r[i0]*m0 - r[i1]*m1)
        g0, g1 = gam*(1.0 - sg*m0*beta), gam*(1.0 - sg*m1*beta)
        c0, c1 = chi[i0]*g0, chi[i1]*g1
        t = 0.5*(c0 + c1)*ds
        s0, s1 = src[i0]/g0**4, src[i1]/g1**4
        e = -np.expm1(-t)
        with np.errstate(divide='ignore', invalid='ignore'):
            w = np.where(t > 1e-3, 1.0 - e/np.where(t > 0, t, 1.0), t/2 - t*t/6 + t**3/24)
        return inten*(1.0 - e) + s1*w + s0*(e - w)   # (S linear in optical depth)
    im[n-1] = np.zeros(ncore + n - 1)
    for i in range(n - 2, -1, -1):
        im[i] = step(i + 1, i, ncore + i, im[i+1][:ncore + i], -1.0)
    ip[0] = inner(mus[0]) if inner else im[0].copy()
    for i in range(1, n):
        a = step(i - 1, i, ncore + i - 1, ip[i-1], 1.0)
        ip[i] = np.append(a, im[i][-1])
    out = np.zeros((5, n))
    for i in range(n):
        m = mus[i]
        for sg, y in ((1.0, ip[i]), (-1.0, im[i])):
            g = gam*(1.0 - sg*m*beta)
            q = chi[i]*g*(y - src[i]/g**4)
            for a, f in enumerate((y, sg*m*y, m*m*y, sg*m*q, q)):
                out[a, i] += 0.5*0.5*((f[1:] + f[:-1])*(m[:-1] - m[1:])).sum()
    return out


def tridiag(ab, y):
    """the solution of a tridiagonal system in scipy's banded form (1, 1)"""
    d, y = ab[1].copy(), y.copy()
    for i in range(1, len(y)):
        m = ab[2, i-1]/d[i-1]
        d[i] -= m*ab[0, i]
        y[i] -= m*y[i-1]
    y[-1] /= d[-1]
    for i in range(len(y) - 2, -1, -1):
        y[i] = (y[i] - ab[0, i+1]*y[i+1])/d[i]
    return y


def static(r, chi, eps, b, flux=None, inner=None, tol=1e-12):
    """gas at rest, S = eps B + (1 - eps) J, by the moment equations with the lines'
    f = K/J and H/J at the top (iterated); flux: r0^2 H at r[0] (eps = 0); else the light
    inner(mu) enters.  -> J, H, K, S, passes, the moment equations' J"""
    n, f, h = len(r), np.full(len(r), 1.0/3.0), 0.5
    j = b.copy() if eps > 0 else np.ones(n)
    hin = None
    for it in range(400):
        g = (3*f - 1)/(f*r)                          # d(fJ)/dr + (3f-1)/(f r) fJ = -chi H
        gi = np.concatenate([[0], np.cumsum(0.5*(g[1:] + g[:-1])*np.diff(r))])
        if eps == 0.0:
            hh = flux/r**2
            q = np.exp(gi - gi[-1])
            y = q*chi*hh
            tail = np.concatenate([np.cumsum((0.5*(y[1:] + y[:-1])*np.diff(r))[::-1])[::-1],
                                   [0]])
            new = (f[-1]*hh[-1]/h + tail)/(q*f)
        else:
            q = np.exp(gi)
            rm = 0.5*(r[1:] + r[:-1])
            w = rm**2/(0.5*(q[1:]*chi[1:] + q[:-1]*chi[:-1])*np.diff(r))
            v = np.empty(n)
            v[1:-1] = (rm[1:]**3 - rm[:-1]**3)/3
            v[0], v[-1] = (rm[0]**3 - r[0]**3)/3, (r[-1]**3 - rm[-1]**3)/3
            ab, rhs = np.zeros((3, n)), v*chi*eps*b
            ab[1] = v*chi*eps
            ab[1, :-1] += w*q[:-1]*f[:-1]
            ab[1, 1:] += w*q[1:]*f[1:]
            ab[0, 1:] = -w*q[1:]*f[1:]
            ab[2, :-1] = -w*q[:-1]*f[:-1]
            ab[1, -1] += r[-1]**2*h
            hp, hm = (0.25, 0.25) if hin is None else hin
            ab[1, 0] += r[0]**2*hm
            rhs[0] += r[0]**2*hp
            new = tridiag(ab, rhs)
        s = eps*b + (1 - eps)*new
        if eps == 0.0:
            i0, h0 = new[0], flux/r[0]**2
            m = rays(r, chi, s, 0.0, lambda mu: i0 + 3*mu*h0)
        else:
            m = rays(r, chi, s, 0.0, inner)
            mu = np.linspace(0, 1, 2001)
            y = mu*inner(mu)
            hp = 0.25*((y[1:] + y[:-1])*np.diff(mu)).sum()
            hin = (hp, (hp - m[1, 0])/m[0, 0])
        d = np.abs(new/j - 1).max()
        j, f, h = new, m[2]/m[0], m[1, -1]/m[0, -1]
        if d < tol and it > 2:
            break
    return m[0], (flux/r**2 if eps == 0 else m[1]), m[2], s, it, j


def thick(r, chi, src, beta, order=4, nr=48):
    """gas moving at beta, far from walls: I = sum_k (-D)^k (S Gamma^-4), D = n.grad/(chi
    Gamma) (chi const); src a function of r.  -> J, H, G (momentum to the gas per c)
    at the radii r"""
    ch = np.polynomial.chebyshev
    a, b = r.min(), r.max()
    a, b = a - 0.02*(b - a), b + 0.02*(b - a)
    x = np.cos(np.pi*np.arange(nr + 1)/nr)
    vx = ch.chebvander(x, nr)
    dv = np.stack([ch.chebval(x, ch.chebder(np.eye(nr + 1)[k])) if k else 0*x
                   for k in range(nr + 1)], 1)
    dr = dv @ np.linalg.inv(vx)*2/(b - a)
    rr = 0.5*(a + b) + 0.5*(b - a)*x
    lg = np.polynomial.legendre
    mu, w = lg.leggauss(16)
    dl = np.stack([lg.legval(mu, lg.legder(np.eye(16)[k])) if k else 0*mu
                   for k in range(16)], 1)
    dmu = dl @ np.linalg.inv(lg.legvander(mu, 15))
    g = (1 - mu*beta)/np.sqrt(1 - beta**2)
    t = src(rr)[:, None]/g**4
    tot, grad = t.copy(), 0
    for k in range(order + 1):
        d = mu*(dr @ t) + (1 - mu**2)/rr[:, None]*(t @ dmu.T)
        grad = grad + d
        t = -d/(chi*g)
        if k < order:
            tot = tot + t
    ev = ch.chebvander((r - 0.5*(a + b))*2/(b - a), nr) @ np.linalg.inv(vx)
    return (ev @ (tot @ w)/2, ev @ (tot @ (w*mu))/2, -ev @ (grad @ (w*mu))/2)


if __name__ == '__main__':   # (self-checks: grid doubling, lines against the series)
    for eps in (0.0, 0.1, 1.0):
        o = []
        for n in (601, 1201):
            r = np.linspace(1, 2, n)
            chi, b = 9600*np.exp(-12*(r - 1)), 1e-3 + np.exp(-((r - 1)/0.25)**2)
            z = static(r, chi, eps, b, 1e-3, lambda m: b[0] + 0*m)
            o.append([q[::(n - 1)//600] for q in z[:3]])
            print('eps', eps, n, 'passes', z[4], 'lines J / moment J', np.abs(z[0]/z[5] - 1).max())
        print('   doubling: J %.1e H/J %.1e f %.1e' % (
            np.abs(o[0][0]/o[1][0] - 1).max(),
            np.abs(o[0][1]/o[0][0] - o[1][1]/o[1][0]).max(),
            np.abs(o[0][2]/o[0][0] - o[1][2]/o[1][0]).max()))

    def s(r):
        return 0.05 + np.exp(-((r - 3)/1.5)**2)
    for bt in (0.0, 0.01):
        for n in (1601, 3201):
            r = np.linspace(3, 5, n)
            m = rays(r, 480.0 + 0*r, s(r), bt, lambda mu: s(3.0) + 0*mu)
            k = slice(n//4, -(n//4), n//8)
            e, f, g = thick(r[k], 480.0, s, bt)
            print('beta', bt, n, 'series against lines: J %.1e H %.1e force %.1e' % (
                abs(m[0][k]/e - 1).max(), abs(m[1][k] - f).max()/abs(f).max(),
                abs(m[3][k] - g).max()/abs(g).max()))
