# spot.py prep | ref | score SET... : transparent full sphere r 1 to 3.1 (no periodic images), surface light 1 but C in one round spot (whole surface cells)
import sys, os, numpy as np
from acc import write, read, T
PI = np.pi; n1, n2, n3 = 60, 128, 256; rf = 1 + 2.1*np.arange(n1+1)/n1; da = PI/n2
SH = [int(np.argmin(abs(0.5*(rf[1:]+rf[:-1]) - r))) for r in (1.15, 1.5, 2.0, 3.0)]
D = {'d5': 1/5, 'd10': 1/10, 'd20': 1/20}; tc, pc = 1.37, 2.03
def uv(t, p): return np.stack([np.sin(t)*np.cos(p), np.sin(t)*np.sin(p), np.cos(t)*np.ones_like(p)], -1)
def hot(d):
    p, t = np.meshgrid((np.arange(n3)+.5)*da, (np.arange(n2)+.5)*da, indexing='ij'); return (uv(t, p) @ uv(np.array(tc), np.array(pc))) > np.cos(np.arcsin(d))
G2 = (0.5 - 0.5/3**0.5, 0.5 + 0.5/3**0.5)
def field(d, X):   # J and vector F/c of the spot (light 1) at points X: integral over the hot cells' surface that the point sees
    k, j = np.nonzero(hot(d)); ns = 3 if d < 0.06 else 2; s = (np.arange(ns)+.5)/ns; J = np.zeros(len(X)); F = np.zeros((len(X), 3))
    for a in s:
        for b in s:
            t, p = (j+a)*da, (k+b)*da; q = uv(t, p); dA = np.sin(t)*da*da/ns**2
            v = X[:, None] - q[None]; r2 = (v**2).sum(-1); mu = (v*q[None]).sum(-1)/np.sqrt(r2); w = np.where(mu > 0, mu, 0)/r2*dA/(4*PI); J += w.sum(1); F += (w[..., None]*v/np.sqrt(r2)[..., None]).sum(1)
    return J, F
class Ref(dict):
    def __init__(s, d): [s.update(ref(d, i)) for i in SH]
def ref(d, I):
    f = '%s/memo/spot2_%s_%d.npz' % (T, d, I)
    if os.path.exists(f): return dict(np.load(f))
    o = {}; k, j = [a.ravel() for a in np.meshgrid(np.arange(n3), np.arange(n2), indexing='ij')]
    for i in (I,):
        h = rf[1]-rf[0]; res = np.zeros((4, n3*n2)); base = np.zeros(4)
        for a in G2:
            for b in G2:
                for c in G2:
                    r, t, p = rf[i]+c*h, (j+a)*da, (k+b)*da; res[0] += field(D[d], r[..., None]*uv(t, p) if np.ndim(r) else r*uv(t, p))[0]/8; base[0] += 0.5*(1-np.sqrt(1-1/r**2))/8
                t, p = (j+a)*da, (k+b)*da; e = uv(t, p); res[1] += (field(D[d], rf[i]*e)[1]*e).sum(1)/4                    # low r face
                r, p = rf[i]+a*h, (k+b)*da; t = j*da; res[2] += (field(D[d], r*uv(t, p))[1]*uv(t+PI/2, p)).sum(1)/4          # low theta face
                t = (j+b)*da; p = k*da; res[3] += (field(D[d], r*uv(t, p))[1]*np.stack([-np.sin(p), np.cos(p), 0*p], -1)).sum(1)/4
        base[1] = 0.25/rf[i]**2; o['s%d' % i] = res; o['b%d' % i] = base
    np.savez(f, **o); return dict(np.load(f))
def ideal126(d, i):   # stand-in for today's rays: exact lines at 7 Gauss mu x 18 phi fixed local directions from each cell centre
    m, w = np.polynomial.legendre.leggauss(7); r = 0.5*(rf[i]+rf[i+1]); H = hot(d); k, j = [a.ravel() for a in np.meshgrid(np.arange(n3), np.arange(n2), indexing='ij')]; t, p = (j+.5)*da, (k+.5)*da
    er, et, ep = uv(t, p), uv(t+PI/2, p), np.stack([-np.sin(p), np.cos(p), 0*p], -1); o = np.zeros((4, len(j))); u = np.zeros((4, len(j)))
    for a in range(7):
        for b in range(18):
            s = np.sqrt(1-m[a]**2); f = 2*PI*(b+.5)/18; n = m[a]*er + s*np.cos(f)*et + s*np.sin(f)*ep; q = r*r*m[a]**2 - r*r + 1
            if m[a] <= 0 or q <= 0: continue
            y = r*er - (r*m[a] - np.sqrt(q))*n; J = np.clip((np.arccos(np.clip(y[:, 2], -1, 1))/da).astype(int), 0, n2-1); K = (np.arctan2(y[:, 1], y[:, 0]) % (2*PI)/da).astype(int) % n3
            v = w[a]/36*np.stack([np.ones(len(j)), np.full(len(j), m[a]), np.full(len(j), s*np.cos(f)), np.full(len(j), s*np.sin(f))]); o += v*H[K, J]; u += v
    return u, o
def pr(tag, d, C, i, y, x, mJ, mF, pk):
    e = y - x; z = [mJ, mF, mF, mF]; print('%-10s %-4s x%-2d r %.2f | rms %% J %.2f F1 %.2f F2 %.2f F3 %.2f | max %% J %.1f F1 %.1f F2 %.1f F3 %.1f | spot signal peak %% of mean J %.0f' % ((tag, d, C, 0.5*(rf[i]+rf[i+1])) + tuple(100*np.sqrt((e[q]**2).mean())/z[q] for q in range(4)) + tuple(100*abs(e[q]).max()/z[q] for q in range(4)) + (pk,)))
if __name__ == '__main__':
    if sys.argv[1] == 'prep':
        print('SHELLS', SH)
        for d in D:
            H = hot(D[d]); print(d, 'surface cells in the spot', H.sum())
            for C in (3, 10):
                bc = np.zeros((4, n3, n2)); bc[0] = 1 + (C-1)*H; write('%s/in/spot_%s_%d' % (T, d, C), rf, 0.0, da, da, 0.0, np.full((n3, n2, n1), 1e-14), np.zeros((n3, n2, n1)), None, bc)
    elif sys.argv[1] == 'ref': ref(sys.argv[2], int(sys.argv[3]))
    else:
        t = da*np.arange(n2+1); h = rf[1]-rf[0]
        for st in sys.argv[2:]:
            for d in D:
                R = Ref(d)
                for C in (3, 10):
                    if st != 'ideal126': U, L = read('%s/out/%s_spot_%s_%d' % (T, st, d, C))
                    for i in SH:
                        s, b = R['s%d' % i], R['b%d' % i]; x = b[:, None] + (C-1)*s
                        if st == 'ideal126': u, o = ideal126(D[d], i); y = u + (C-1)*o
                        else:
                            F2 = np.zeros((n3, n2)); F2[:, 1:] = (U[9][:, :-1] - U[8][:, 1:])[..., i]; F3 = (np.roll(U[11], 1, 0) - U[10])[..., i]; ar = 0.5*(rf[i+1]**2 - rf[i]**2); a2 = np.maximum(ar*np.sin(t[:-1])*da, 1e-30)
                            y = np.stack([U[0][..., i], L[..., i]/(rf[i]**2*(np.cos(t[:-1]) - np.cos(t[1:]))*da), F2/a2, F3/(ar*da)]).reshape(4, -1)
                        # (equatorial band: 30 to 150 degrees, the polar cells of this sphere are slivers no star wedge has)
                        J = np.tile(np.arange(n2), n3); q = (J >= n2//6) & (J < n2 - n2//6)
                        pr(st, d, C, i, y[:, q], x[:, q], b[0], b[1], 100*(C-1)*s[0].max()/b[0])
