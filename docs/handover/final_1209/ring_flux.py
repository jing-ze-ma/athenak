#!/usr/bin/env python3
"""Rule 2: is the ring-mean F_phi asked for by the moment equation?  (AVGAUDIT)

  python3 ring_flux.py BIN_DIR --vett DIR [--last N] [--table F] [--grid F] [--shells A:B]
      [--near DIR ...] [--jump 0.01]

Reads only; lat_chi.py beside it; ordinary hydro_w + vet dumps, the last N (default 9).
F (vet_f) is the flux whose force the gas feels, Phi (vet_phi) the face energy fluxes'
cell mean: from E, D, chi with the code's own face averages, no L_z return in it.  Both
in the lab frame, so F - Phi holds no 4/3 v E; F' = F - 4/3 v E, Phi' = Phi - 4/3 v E.
<> is the mean over a phi ring (phi) or a theta line (theta: the control, no L_z return
there), rms over the rings (lines) of a shell.
  m  rms <F - Phi> / rms lateral F' of the shell (per component)           in %
  f  rms of sum(chi (F - Phi)/c) / sum(rho) over the ring (line)           in % of g
  q  rms <F - Phi> / rms <Phi'>
  r  rule 2's ratio rms <F'_phi> / rms <F'_theta>, and the same of Phi'
  d  <F'> against <D'>, D' = -c dE/(3 tau + |dE|/E) at the faces, from E and the gas alone
     (no rays, no L_z return): slope, correlation, and rule 2's ratio of D'; information
  l  lat_pair.py's lateral force error |F' - Phi'|/|Phi'|, weight chi, cells of w ~ 0
WITHOUT JUMPS: every quantity again without the cells whose E jumped for one cycle, and
their 26 neighbours: |ln E(n) - (ln E(n-1) + ln E(n+1))/2| less the shell's median > --jump.
It needs the vet dumps of cycles n-1 and n+1, here or in --near; with one of them,
|ln E(n) - ln E(n+-1)| (which also takes the cells that jumped in the other cycle).
SHIFTED MASK: control, the same mask moved sideways by half the wedge: as many cells left
out, but not those that jumped.
Per shell over the dumps (Q: quadratic mean): BIG if m > 10 or f > 0.1 in phi in >= 1/3 of
the dumps;  FAULT = BIG and Q(phi) > 1.5 Q(theta) in the quantity that is over its limit;
BOTH = BIG without that excess;  small otherwise.
STAR'S OWN FLUX (the last lines) needs, in --shells: (1) every shell small; (2) Q(q) phi /
theta between 1/1.5 and 1.5 where one is > 0.1; (3) wherever r is outside 1/1.5 to 1.5,
the same ratio of Phi' within 20 % of it.  The code's fault: a FAULT shell, or (2) missed
upwards in the same shell of two runs.  Else undecided.
"""
import argparse
import glob
import os
import sys

import numpy as np

import lat_chi as lc


def rms(q):
    return float(np.sqrt(np.mean(q*q)))


def cycle(path):   # of a dump's header
    with open(path, 'rb') as fp:
        fp.readline()
        for _ in range(int(fp.readline().split(b'=')[-1])):
            k = fp.readline().split(b'=')
            if k[0].strip() == b'cycle':
                return int(k[1])
    sys.exit('FATAL: no cycle in ' + path)


def jumped(e, near, lim, per):   # cells to leave out (+-1 cell; lateral wraps)
    y = np.log(e) - sum(np.log(q) for q in near)/len(near)
    b = abs(y - np.median(y, (0, 1))) > lim
    n = b.mean((0, 1))
    for ax in (0, 1, 2):
        p, q = np.roll(b, 1, ax), np.roll(b, -1, ax)
        if ax == 2 or (ax == 1 and not per):
            p[(np.s_[:],)*ax + (0,)] = q[(np.s_[:],)*ax + (-1,)] = False
        b = b | p | q
    return b, n


def shell(h, x, i, g, tab, u, geo, c, gm, c0, bad):
    tu, du, ku, gm1 = u
    s = np.s_[::g, ::g, i]
    d = h['dens'][s].astype(float)
    chi = d*ku*lc.kappa(tab, gm1*h['eint'][s]/d*tu, d*du)
    e = x['vet_e'][s].astype(float)
    r, t0, t1, dp, per = geo
    n3, n2 = d.shape
    th = t0 + (np.arange(n2) + .5)*(t1 - t0)/n2
    wid = {2: r*(t1 - t0)/n2 + 0*e, 3: r*np.sin(th)[None, :]*dp/n3 + 0*e}
    z = np.ones(d.shape) if bad is None else 1. - bad[s]
    av = lambda q, ax: (q*z).sum(ax)/np.maximum(z.sum(ax), 1)
    rm = lambda q: np.sqrt((z*q*q).sum()/max(z.sum(), 1))
    fr = x['vet_f1'][s] - 4/3*h['velx'][s].astype(float)*e
    o, lat, dif = {}, [], []
    for n, v, ax in ((2, 'vely', 1), (3, 'velz', 0)):
        a = 4/3*h[v][s].astype(float)*e
        f, p = x['vet_f%d' % n][s].astype(float), x['vet_phi%d' % n][s].astype(float)
        lat.append(f - a)
        dif.append((p - a, chi*z))
        t = .5*chi*wid[n]   # low faces: -c dE/(3 tau + |dE|/E), |.| <= c E
        de, es = e - np.roll(e, 1, ax), e + np.roll(e, 1, ax)
        w = -c*de/(3*(t + np.roll(t, 1, ax)) + 2*abs(de)/es)
        if n == 2 and not per:
            w[:, 0] = 0.
        gd = .5*(w + np.roll(w, -1, ax))
        F, P, G = [av(q, ax) for q in (f - a, p - a, gd)]
        o[n] = [rms(av(f - p, ax)), rms((z*chi*(f - p)).sum(ax)/np.maximum(
                    (z*d).sum(ax), 1e-300))/c*r*r/gm*100,
                rms(P), rms(F), rms(G), (F*G).mean()/max((G*G).mean(), 1e-300),
                (F*G).mean()/max(rms(F)*rms(G), 1e-300)]
    L = max(np.sqrt(.5*(rm(lat[0])**2 + rm(lat[1])**2)), 1e-300)
    ok = np.sqrt(fr*fr + lat[0]**2 + lat[1]**2) < c0*c*e
    ok = np.all([ok] + [np.roll(ok, q, p) for p in (0, 1) for q in (1, -1)], axis=0)
    le = {n: np.sqrt((w*ok*(f - p)**2).sum()/max((w*ok*p*p).sum(), 1e-300))
          for n, f, (p, w) in zip((2, 3), lat, dif)}
    return chi.mean(), [[100*o[n][0]/L, o[n][1], o[n][0]/max(o[n][2], 1e-300), o[n][3], o[n][2],
                         o[n][4], o[n][5], o[n][6], le[n]] for n in (3, 2)]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('bin')
    ap.add_argument('--vett', required=True)
    ap.add_argument('--last', type=int, default=9)
    ap.add_argument('--table')
    ap.add_argument('--grid')
    ap.add_argument('--shells', default='244:252')
    ap.add_argument('--near', nargs='*', default=[])
    ap.add_argument('--jump', type=float, default=.01)
    a = ap.parse_args()
    sys.path.insert(0, a.vett)
    import vett
    H, V = [sorted(glob.glob(os.path.join(a.bin, '*.%s.[0-9]*.bin' % k)))[-a.last:]
            for k in ('hydro_w', 'vet')]
    if len(H) != len(V) or not H:
        sys.exit('FATAL: %d hydro_w, %d vet dumps' % (len(H), len(V)))
    k = {cycle(p): (p, q) for p, q in zip(H, V)}   # (a run's last cycle may be there twice)
    H, V = zip(*k.values())
    by = {cycle(p): p for b in a.near + [a.bin]
          for p in glob.glob(os.path.join(b, '*.vet.[0-9]*.bin'))}
    res, taus, idx = ([], [], []), [], range(*map(int, a.shells.split(':')))
    for ph, pv in zip(H, V):
        a.dump = ph
        h, deck, tab, rf, fac, tu, du, ku, gm1 = lc.load(a)
        x = vett.read_bin(pv)
        n = x['cycle']
        if n != h['cycle']:
            sys.exit('FATAL: %s cycle %d, %s cycle %d' % (ph, h['cycle'], pv, n))
        me, rv = deck['mesh'], deck.get('rad_vet') or deck['rad_m1']
        c, c0 = float(rv['c_light']), float(rv.get('closure_w_c0', .3))
        gm, rc = float(deck['problem']['star_gm']), .5*(rf[1:] + rf[:-1])
        g0 = [float(me[k]) for k in ('x2min', 'x2max')] + [
            float(me['x3max']) - float(me['x3min']), me.get('ix2_bc') == 'periodic']
        near = [by[k] for k in (n - 1, n + 1) if k in by]
        bad, sh = None, None
        if near:
            bad, sh = jumped(x['vet_e'].astype(float), [vett.read_bin(p)['vet_e'].astype(
                float) for p in near], a.jump, g0[3])
        out = [[shell(h, x, i, fac[i], tab, (tu, du, ku, gm1), [rc[i]] + g0, c, gm, c0, b)
                for i in range(len(rc))] for b in (
                    [None, bad, np.roll(bad, [q//2//fac.max()*fac.max() for q in bad.shape[:2]],
                                        (0, 1))] if near else [None])]
        tau = np.cumsum((np.array([q[0] for q in out[0]])*np.diff(rf))[::-1])[::-1]
        taus.append(tau)
        print('DUMP %s cycle %d t %.5e; neighbour cycles: %d' % (
            os.path.basename(ph), n, h['time'], len(near)))
        for k, o in enumerate(out):
            res[k].append([q[1] for q in o])
            for i in idx:
                p, t = o[i][1]
                print('%4d tau %7.3g %s | phi, theta: m %5.2f %5.2f  f %6.3f %6.3f  q %.3f %.3f | '
                      'r %.2f Phi %.2f D %.2f | d slope %.2f %.2f corr %.2f %.2f | l %.4f %.4f' % (
                          i, tau[i], ('all', 'no jumps (cells %.1e, left out %.1e)' % (
                              sh[i], bad[..., i].mean()) if near else '', 'shifted mask')[k],
                          p[0], t[0], p[1], t[1], p[2], t[2], p[3]/t[3], p[4]/t[4], p[5]/t[5], p[6], t[6], p[7], t[7],
                          p[8], t[8]), flush=True)
    for k, t in ((0, 'ALL CELLS'), (1, 'WITHOUT JUMPS'), (2, 'SHIFTED MASK')):
        if res[k]:
            report(a, np.array(res[k]), np.mean(taus, 0), t)


def report(a, R, tau, title):   # R: (dump, shell, phi | theta, quantity)
    n, Q = len(R), np.sqrt((R**2).mean(0))
    print('%s, %d dumps of %s\nshell tau | Q(m) phi theta, dumps over 10 %% | Q(f) phi theta, '
          'dumps over 0.1 %% | Q(q) phi theta | r of the time sums, F Phi | l phi theta | '
          'verdict' % (title, n, a.bin))
    name = {}
    for i in np.where((tau > .01) & (tau < 100))[0]:
        over = [int((R[:, i, 0, k] > lim).sum()) for k, lim in ((0, 10.), (1, .1))]
        big = [3*k >= n and k > 0 for k in over]
        ex = [Q[i, 0, k] > 1.5*Q[i, 1, k] for k in (0, 1)]
        v = 'FAULT' if any(p and q for p, q in zip(big, ex)) else 'BOTH' if any(big) else 'small'
        name.setdefault(v, []).append(int(i))
        print('%4d %8.3g | %6.2f %6.2f %d | %7.3f %7.3f %d | %.3f %.3f | %.2f %.2f | %.4f %.4f | %s' % (
            i, tau[i], Q[i, 0, 0], Q[i, 1, 0], over[0], Q[i, 0, 1], Q[i, 1, 1], over[1],
            Q[i, 0, 2], Q[i, 1, 2], Q[i, 0, 3]/Q[i, 1, 3], Q[i, 0, 4]/Q[i, 1, 4],
            Q[i, 0, 8], Q[i, 1, 8], v))
    for v in ('FAULT', 'BOTH', 'small'):
        print('%s: %d shells %s' % (v, len(name.get(v, [])), name.get(v, [])))
    sh = np.arange(*map(int, a.shells.split(':')))
    qr = np.where(Q[sh, :, 2].max(1) > .1, Q[sh, 0, 2]/Q[sh, 1, 2], 1.)
    rr = R[:, sh, 0, :]/R[:, sh, 1, :]
    out = (rr[..., 3] > 1.5) | (rr[..., 3] < 1/1.5)
    off = np.where(out, abs(np.log(rr[..., 3]/rr[..., 4])), 0.)
    fit = off <= np.log(1.2)
    print('shells %s: (1) small in %d of %d; (2) Q(q) phi/theta %.2f to %.2f: %s; (3) r outside '
          '1/1.5 to 1.5 in %d shell-dumps, Phi within 20 %% in %d, farthest %.2fx' % (
              a.shells, sum(i in name.get('small', []) for i in sh), len(sh), qr.min(), qr.max(),
              'met' if qr.min() > 1/1.5 and qr.max() < 1.5 else 'MISSED', out.sum(),
              (out & fit).sum(), np.exp(off.max())))
    for lo, hi in ((3, 30), (30, 100)):
        s = (tau > lo) & (tau < hi)
        if s.any():
            print('tau %d-%d: median l phi %.4f theta %.4f' % (lo, hi, *np.median(Q[s, :, 8], 0)))


if __name__ == '__main__':
    main()
