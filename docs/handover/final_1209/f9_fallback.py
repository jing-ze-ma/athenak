#!/usr/bin/env python3
"""Well-balanced x1 PLM at pressure extrema on an evolved star dump (MHDAUDIT, F9).

Today every extremum of p drops the hydrostatic background; with <hydro>/wb_ext_ref it stays
where the background turns round the same way.  Arms: today, key, kept (it always stays).

  python3 f9_fallback.py RUN.hydro_w.N.bin RUN.vet.M.bin --vett DIR [--tens RUN.vet_vet.L.bin]
                         [--table F] [--grid F] [--r R0,R1,...]

Reads only.  Dumps of the same cycle; --vett, --table, --grid as lat_chi.py (same directory).
a_ref: shell sum of chi (F - 4/3 v E)/c over that of rho; with --tens -div P instead (both
are compared).  --r: bands in r [cm] instead of tau.  Walk, PLM and HLLC are the code's
(polytropic walk, gamma law).
Error: the state averaged 2x in r against the momentum change of its fine cells, where the
three arms agree on the fine cells to 1e-6 g; rms in units of g.
RULE: per band, key <= 1.01 today (a) in all coarse fallback cells, (b) in the coarse cells
where key and today differ; bands with < 30 cells are not judged.
Self test: bsg, cycle 25088, --tens, --r 2.087e12,3.339e12,3.618e12,3.792e12.
"""
import argparse
import sys

import numpy as np

import lat_chi as lc

G = 5/3


def plm(qm, q, qp, g):   # PLM_nonuniform: left state of the upper, right of the lower face
    dl, dr, hl, hr = g
    cl, cr, sl, sr = dl/hl, dr/hr, (q - qm)/dl, (qp - q)/dr
    s = sl*sr*(cr*sl + cl*sr)/(sl**2 + (cr + cl - 2)*sl*sr + sr**2)
    s = np.where(sl*sr > 0, s, 0.)
    return q + s*hr, q - s*hl


def walk(d, p, pc, pf):   # WBBackgroundStencil: p at im1, imh, iph, ip1; flattened cells
    t = p/d
    tm, ti, tp, di, pi = t[..., :-2], t[..., 1:-1], t[..., 2:], d[..., 1:-1], p[..., 1:-1]
    h = [pc[:-2], pf[1:-2], pc[1:-1], pf[2:-1], pc[2:]]
    sm, sp, fm, fp = h[2] - h[0], h[4] - h[2], h[2] - h[1], h[3] - h[2]
    w = np.minimum(np.minimum(4*fm*(sm - fm)/sm**2, 4*fp*(sp - fp)/sp**2),
                   2*sm*sp/(sm**2 + sp**2))
    w = np.clip((w - .1)/.4, 0, 1)
    w = w*w*(3 - 2*w)
    ac = (tp - tm)/(h[4] - h[0])

    def seg(a, tn, d0, t0, k0, dp):
        tw = t0 + a*dp
        t1 = np.where(abs(tw - tn) <= (1 - w)*1e-12*tn, tn, tw)
        t1 = np.minimum(np.maximum(t1, np.minimum(ti, tn)*(1 - .5*w)),
                        np.maximum(ti, tn)*(1 + .5*w))
        k = -(1 + np.where(t1 == tw, a, (t1 - t0)/dp))/t1
        return d0*np.exp(.5*(k0 + k)*dp), t1, k
    ps, ok = [], True
    for tn, s, f, n in ((tm, sm, 1, 0), (tp, sp, 3, 4)):
        a = np.where(w == 1, ac, w*ac + (1 - w)*(tn - ti)/(h[n] - h[2]))
        d1, t1, k1 = seg(a, tn, di, ti, -(1 + a)/ti, h[f] - h[2])
        d2, t2, _ = seg(a, tn, d1, t1, k1, h[n] - h[f])
        ps += [d1*t1, d2*t2]
        for z, c in ((d1, di), (d2, di), (d1*t1, pi), (d2*t2, pi)):
            ok = ok & (z > 1e-6*c) & (z < 1e6*c)   # (WBGuard; False for nan)
    return [np.where(ok, ps[q], pi) for q in (1, 0, 2, 3)], ~ok


def hllc(rl, ul, pl, rr, ur, pr):   # momentum flux
    al = (G + 1)/(2*G)
    a, b = np.sqrt(G*pl/rl), np.sqrt(G*pr/rr)
    pm = .5*(pl + pr + (ul - ur)*.25*(rl + rr)*(a + b))
    sl = ul - a*np.sqrt(1 + al*np.maximum(pm/pl - 1, 0))
    sr = ur + b*np.sqrt(1 + al*np.maximum(pm/pr - 1, 0))
    bp, bm = np.maximum(sr, 1e-20), np.minimum(sl, -1e-20)
    ml, mr = rl*(ul - sl), -rr*(ur - sr)
    tl, tr = pl + ml*ul, pr - mr*ur
    am, cp = (tl - tr)/(ml + mr), np.maximum((ml*tr + mr*tl)/(ml + mr), 0)
    fl, fr = rl*(ul - bm)*ul + pl, rr*(ur - bp)*ur + pr
    return np.where(am >= 0, (am*fl - bm*cp)/(am - bm), (bp*cp - am*fr)/(bp - am))


def arms(d, v, p, xf, x, gm, a):
    """acceleration of cells 2..n-3 (today, key, kept); fallback, key acts"""
    up, lo = gm*(1/x - 1/xf[1:]) - a*(xf[1:] - x), gm*(1/xf[:-1] - 1/x) - a*(x - xf[:-1])
    pf = np.r_[0, np.cumsum(up + lo)]
    pc = pf[:-1] + lo
    g = (x[1:-1] - x[:-2], x[2:] - x[1:-1], x[1:-1] - xf[1:-2], xf[2:-1] - x[1:-1])
    c = np.s_[..., 1:-1]
    (q0, q1, q2, q3), bad = walk(d, p, pc, pf)
    pi, ar, vo = p[c], xf**2, np.diff(xf**3)/3
    wl, wr = plm(p[..., :-2] - q0, 0*pi, p[..., 2:] - q3, g)
    wl, wr = wl + q2, wr + q1
    sl, sr = plm(p[..., :-2], pi, p[..., 2:], g)
    rl, rr = plm(d[..., :-2], d[c], d[..., 2:], g)
    ul, ur = plm(v[..., :-2], v[c], v[..., 2:], g)
    neg = (wl < 0) | (wr < 0)
    ext = (pi - p[..., :-2])*(p[..., 2:] - pi) <= 0
    own = ((pi - q0)*(q3 - pi) < 0) & ((pi - q0)*(pi - p[..., :-2]) > 0)
    # (own: the background turns round the same way)
    q1, q2 = (np.where(bad, pi + d[c]*(pc - pf[:-1])[1:-1], q1),
              np.where(bad, pi - d[c]*(pf[1:] - pc)[1:-1], q2))
    src = ((ar[2:-1]*(q2 - pi) + ar[1:-2]*(pi - q1))/vo[1:-1])[c]
    out = []
    for fb in (neg | ext, neg | (ext & ~own), neg):
        pl, pr = np.where(fb, sl, wl), np.where(fb, sr, wr)
        f = hllc(*(z[..., :-1] for z in (rl, ul, pl)), *(z[..., 1:] for z in (rr, ur, pr)))
        out.append((src + (ar[3:-2]*(pi[c] - f[..., 1:]) - ar[2:-3]*(pi[c] - f[..., :-1])) /
                    vo[2:-2])/d[..., 2:-2])
    return out, (neg | ext)[c], (ext & own & ~neg)[c]


def centroid(xf):
    return .75*np.diff(xf**4)/np.diff(xf**3)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    for a in ('dump', 'vet', '--vett', '--tens', '--table', '--grid', '--r'):
        ap.add_argument(a, **({'required': True} if a == '--vett' else {}))
    a = ap.parse_args()
    h, deck, tab, rf, f, tu, du, ku, gm1 = lc.load(a)
    import vett
    e = vett.read_bin(a.vet)
    t = vett.read_bin(a.tens) if a.tens else None
    for z in (e, t):
        if z and z['cycle'] != h['cycle']:
            sys.exit('FATAL: cycles %d and %d' % (z['cycle'], h['cycle']))
    hy, pb, me = deck.get('hydro') or deck['mhd'], deck['problem'], deck['mesh']
    if abs(gm1 - 2/3) > 1e-9 or hy.get('wb_option') != 'polytropic' or \
       pb.get('star_wb_grav_window', 'false') not in ('false', '0'):
        sys.exit('FATAL: gamma = 5/3, wb_option = polytropic, no star_wb_grav_window only')
    gm, rmx = float(pb.get('star_gm') or pb['he_gm']), float(hy['wb_rmax'])
    cl = float((deck.get('rad_vet') or deck['rad_m1'])['c_light'])
    n1, x, n2 = len(rf) - 1, centroid(rf), h['dens'].shape[1]
    th = np.linspace(float(me['x2min']), float(me['x2max']), n2 + 1)
    s = [[] for _ in range(5)]   # shell means: rho, chi, chi F0/c, P_rr, P_tt + P_pp
    for i in range(n1):
        c = np.s_[::f[i], ::f[i], i]
        w = -np.diff(np.cos(th[::f[i]]))
        av = (lambda q, w=w: (q.mean(0)*w).sum()/w.sum())
        d, er = h['dens'][c].astype(float), e['vet_e'][c].astype(float)
        chi = d*ku*lc.kappa(tab, gm1*h['eint'][c]/d*tu, d*du)
        v = [d, chi, chi*(e['vet_f1'][c] - 4/3*h['velx'][c]*er)/cl]
        v += [er*t['vet_d11'][c], er*(t['vet_d22'][c] + t['vet_d33'][c])] if t else [d, d]
        for q, z in zip(s, v):
            q.append(av(z))
    rb, chi, fo, prr, ptt = np.array(s)
    g, tau, ins = gm/x**2, np.cumsum((chi*np.diff(rf))[::-1])[::-1], x < rmx
    ar = fo/rb
    if t:
        a2 = -(np.gradient(prr, x) + (2*prr - ptt)/x)/rb
        for lo, hi in ((100, 1e99), (1, 100), (.01, 1)):
            m = (tau > lo) & (tau <= hi) & ins
            if m.any():
                print('a_ref, tau %g-%g: chi F - (-div P), over g: median %.1e, max %.1e' % (
                    lo, hi, *(q(abs(ar - a2)[m]/g[m]) for q in (np.median, np.max))))
        ar = a2
    print('cycle %d time %.6e; shells inside wb_rmax %d, with a_ref > g %d, sign changes of '
          'g - a_ref %d' % (h['cycle'], h['time'], ins.sum(), (ar > g)[ins].sum(),
                            (np.diff(np.sign(g - ar)[ins]) != 0).sum()))
    y, ed = (x, [float(q) for q in a.r.split(',')]) if a.r else (tau, [.01, 1, 100, 1e99])
    nb = len(ed) - 1
    fine, crs = np.zeros((4, n1)), np.zeros((nb, 2, 4))
    rows = [(q['i0'], q['dens'].shape[2], q['f']) for q in h.get('_rows', [])] or [(0, n1, 1)]
    np.seterr(all='ignore')
    for i0, n, fa in rows:
        n -= n % 2
        c, xr, vo = np.s_[i0:i0 + n], rf[i0:i0 + n + 1], np.diff(rf[i0:i0 + n + 1]**3)/3
        xc, w = centroid(xr[::2]), -np.diff(np.cos(th[::fa]))[None, :, None]

        def two(q):
            return (q*vo).reshape(q.shape[:-1] + (n//2, 2)).sum(-1)
        ac = two(rb[c]*ar[c])/two(rb[c])
        yc = .5*(y[c][::2] + y[c][1::2])[2:-2] if not a.r else xc[2:-2]
        for k in range(0, h['dens'].shape[0], 8*fa):
            d, v, p = [h[q][k:k + 8*fa:fa, ::fa, c].astype(float)
                       for q in ('dens', 'velx', 'eint')]
            p *= gm1
            o, fb, act = arms(d, v, p, xr, x[c], gm, ar[c])
            q = np.s_[i0 + 2:i0 + n - 2]
            ww = w*np.ones(fb.shape)
            for j, z in enumerate((ww, ww*fb, ww*act, ww*d[..., 2:-2]*(o[1] - o[0]))):
                fine[j, q] += z.sum((0, 1))
            z = np.zeros((3,) + d.shape)
            z[..., 2:-2] = o
            m = two(d)
            z = (two(d*z)/m)[..., 2:-2]
            b, fb, act = arms(m/two(0*d + 1), two(d*v)/m, two(p)/two(0*d + 1), xr[::2], xc,
                              gm, ac)
            gc = gm/xc[2:-2]**2
            ok = (z.max(0) - z.min(0) < 1e-6*gc) & (xc[2:-2] < rmx)
            b = [((q - z[0])/gc)**2 for q in b]
            dif = abs(np.sqrt(b[0]) - np.sqrt(b[1])) > 1e-6
            for j in range(nb):
                u = ok & (yc > ed[j]) & (yc <= ed[j + 1])
                for l, r in enumerate((u & fb, u & dif)):
                    crs[j, l] += [r.sum()] + [q[r].sum() for q in b]
    sh = fine[3]/np.maximum(fine[0], 1e-99)/(rb*g)
    bad = 0
    print('band | share of cells: fallback, key acts | max |net shell force|, key - today, '
          'over rho g | cells, rms error/g today, key, kept')
    for j in range(nb):
        m = (y > ed[j]) & (y <= ed[j + 1]) & ins & (fine[0] > 0)
        if not m.any():
            continue
        u = fine[:, m].sum(1)
        print('%s %.4g-%.4g | %.3e %.3e | %.1e' % ('r' if a.r else 'tau', ed[j], ed[j + 1],
                                                  u[1]/u[0], u[2]/u[0], abs(sh[m]).max()))
        for l, nm in enumerate(('(a) fallback cells', '(b) key and today differ')):
            n, q = crs[j, l, 0], np.sqrt(crs[j, l, 1:]/max(crs[j, l, 0], 1))
            v = 'not judged' if n < 30 else 'OK' if q[1] <= 1.01*q[0] else 'WORSE'
            bad += v == 'WORSE'
            print('    %-25s %7d  %.4f %.4f %.4f  %s' % (nm, n, *q, v))
    print('RULE: ' + ('MISSED in %d places' % bad if bad else 'MET in every judged band'))


if __name__ == '__main__':
    main()
