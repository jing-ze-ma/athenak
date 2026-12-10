#!/usr/bin/env python3
"""PF_PROBE dumps: size and right form of two direction-dependent averages (PHOTFORCE).

  python3 lat_probe.py RUN.hydro_w.N.bin RUN.vet.M.bin --h H --vett DIR

H: the last 'HRFLUX thin share ... (h H)' of the log (stage length).  lat_chi.py beside it.
(b) the rays' energy flux at a lateral face: own (the rays' sum, today) | depth (as x1).
(c) the thin share w of the cell's lateral F: x1 (the x1 faces', today) | six (one w of all
    six faces) | own (the component's own faces, its own width).
size: rms change / rms lateral force chi F'/c of the shell ((b): chi dPhi/c, upper bound).
right: the state 2x2 coarsened, each form on it against the fine answer of every form; w
of the coarse faces rebuilt from the coarse cells (H'/J, C1 J-weighted), not averaged.
w check: the fine w rebuilt the same way against the dumped w, must be < 1e-3 rms.
F_phi includes HrCellFlux's L_z ring return, rebuilt for every form of (c), fine and
coarse, with that form's w; ring check: today's form against the dumped ring term (dumps of
43fe2c1ed have none: 0 printed, the rebuilt F_phi is the check).
Cells that flux_cone cut, and the coarse cells that hold one, are left out of every rms.
"""
import argparse
import sys

import numpy as np

import lat_chi as lc


def mean2(q):   # 2x2 cells -> 1
    return .25*(q[::2, ::2] + q[1::2, ::2] + q[::2, 1::2] + q[1::2, 1::2])


def rms(q, ok=None):   # (over the cells ok)
    q = q if ok is None else q[ok]
    return np.sqrt(np.mean(q*q)) if q.size else 0.


def depth(hl, hr, up, tl, tr):   # FaceBracket's x1 form, g = 1; up: the upwind sum
    td, to = np.where(up > 0, tl, tr), np.where(up > 0, tr, tl)
    mx = np.maximum(np.maximum(abs(hl), abs(hr)), 1e-300)
    e = np.where(hl*hr > 0, 1 - np.minimum(abs(hl), abs(hr))/mx, 1.)*np.exp(-td)
    return (1 - e)*(tr*hl + tl*hr)/(tl + tr) + e*up


def thick(fy, hp, hm, tl, tr, up):   # (thick donor, thin cell)
    td, to = np.where(up > 0, tl, tr), np.where(up > 0, tr, tl)
    return fy + np.expm1(-td)**2*np.exp(-to)*(hp + hm - fy)


FORMS = ('own', 'depth', 'e', 'both', 'sym', 'fr', 'frd', 'frs')


def form(k, pl, ml, pr, mr, up, tl, tr):   # half ranges H+, H- of the left, right cell
    hl, hr, sm = pl + ml, pr + mr, np.maximum(np.maximum(pl - ml, pr - mr), 1e-300)
    if k == 'own':
        return up
    if k == 'depth':
        return thick(depth(hl, hr, up, tl, tr), pl, mr, tl, tr, up)
    e = np.minimum(abs(hl - hr)/sm, 1)
    if k[0] == 'f':   # (today's e, but over |up| too where the faces' sum is the largest)
        e = np.minimum(abs(hl - hr)/np.maximum(np.maximum(abs(hl), abs(hr)), np.maximum(abs(up), 1e-300)), 1)
    a = np.where(up > 0, 1., 0.) if k in ('e', 'fr') else .5*(1 + np.clip(up/sm, -1, 1))
    bl, br = np.expm1(-tl)**2*np.exp(-tr), np.expm1(-tr)**2*np.exp(-tl)
    x, b = a*np.exp(-tl) + (1 - a)*np.exp(-tr), a*bl + (1 - a)*br
    if k in ('sym', 'frs'):
        x, b = 1 - np.expm1(-tl)*np.expm1(-tr), bl + br
    f = (1 - e*x)*(tr*hl + tl*hr)/(tl + tr) + e*x*up
    return f + b*(pl + mr - f)


def row(w, dl, p, c, q):   # HrCellFlux's F, thin share w, relaxation length dl
    s, dv, tg, chi = p
    ws = w/np.where(w < 1, dl*c*(1 - w), 1.)
    f = (s - (1 - w)*dv + (w*chi/c + ws)*tg)/(q + chi/c + ws)
    return np.where(w < 1, f, tg)


def ring(w, dl, p, c, q):   # the L_z the thin share takes off a phi ring, returned as w
    g = q + p[3]/c          # (V and R are the same along the ring)
    n = (g*(row(w, dl, p, c, q) - row(0*w, dl, p, c, q))).sum(0)
    d = (w*g).sum(0)
    return -w*np.where(d > 0, n/np.where(d > 0, d, 1.), 0.)


def split(w, dl, p, c, q, v):   # each term's ring sum over sum(w g): they add up to -ring/w
    s, dv, tg, chi = p
    g = q + chi/c
    ws = np.where(w < 1, 1/np.where(w < 1, dl*c*(1 - w), 1.), 0.)
    X = g + w*ws
    cs = np.where(w < 1, -w*ws/g/X, -1/g)
    cd = np.where(w < 1, w*(1 + ws/g)/X, 1/g)
    T = {'stress': cd*dv, 'F^n + source': cs*s, 'rays': np.where(w < 1, w*(chi/c + ws)/X, 1.)*tg}
    if 'dvr' in v:   # (dvt: r + theta)
        T = {'r-phi': cd*v['dvr'], 'theta-phi': cd*(v['dvt'] - v['dvr']),
             'phi-phi': cd*(dv - v['dvt']), 'levers*': cd*v['lev'], 'F^n': cs*v['qfn'],
             'source': cs*(s - v['qfn']), 'rays': T['rays']}
    # (g dF = f x: f uneven along the ring, the part that one f per ring would remove)
    x = dv + np.where(w < 1, ((chi/c + ws)*g*tg - ws*s)/(g + ws), g*tg - s)
    T['uneven f*'] = (cd - (g*cd).mean(0)/g)*x
    d = (w*g).sum(0)
    return {k: np.where(d > 0, (g*T[k]).sum(0)/np.where(d > 0, d, 1.), 0.) for k in T}


def thin(u, wid):   # ThinG per direction from (J, J H' (3), J C1, chi, kappa_P rho)
    h = np.sqrt(sum(q*q for q in u[1:4]))/u[0]
    e = np.minimum(u[6]/u[5], 1)
    return [np.maximum(h, (1 - (1 - e)*(1 - np.exp(-u[5]*q)))*u[4]/u[0]/1.5) for q in wid]


CT, SH, GL = {}, {}, {}


def glow(a, z):
    o = lambda p, q: p/max(q, 1e-300)
    s = '%d / %d  %.4f / %.4f  %.4f / %.4f' % (a[1][0], a[2][0], o(a[1][0], a[0][0]), o(a[2][0], a[0][0]),
                                               o(a[1][2], a[0][2]), o(a[2][2], a[0][2]))
    for m in (1, 2):
        s += '  %s%.3f %.3f  %.3f %.3f %.3f' % ('/ ' if m == 2 else '', *(o(k, a[m][2]) for k in a[m][3:8]))
    return s + ('  %.1e %.1e %.1e' % (z[len(z)//2], z[int(.99*(len(z) - 1))], z[-1]) if len(z) else '  -')


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    for a in ('dump', 'vet', '--vett', '--h'):
        ap.add_argument(a, **({'required': True} if a in ('--vett', '--h') else {}))
    a = ap.parse_args()
    sys.path.insert(0, a.vett)
    import vett
    deck, h, x = lc.header_deck(a.dump, vett), vett.read_bin(a.dump), vett.read_bin(a.vet)
    rf = np.array(x['_x1f'], float)
    fac = np.ones(len(rf) - 1, int)   # (a layered mesh: each shell on its own cells)
    for p in x.get('_rows', []):
        fac[p['i0']:p['i0'] + p['vet_e'].shape[2]] = p['f']
    if x['cycle'] != h['cycle']:
        sys.exit('FATAL: cycles %d and %d' % (h['cycle'], x['cycle']))
    rv, me = deck['rad_vet'], deck['mesh']
    c = float(rv['c_light'])
    q = 1/(c*c*float(a.h))
    t0, t1 = float(me['x2min']), float(me['x2max'])
    n3, n2, n1 = h['dens'].shape
    per = me.get('ix2_bc') == 'periodic'
    rd, dr = .5*(rf[1:] + rf[:-1]), np.diff(rf)
    cut = np.s_[:] if per else np.s_[:, 2:-2]
    tau = np.cumsum((x['vet_chi'].mean((0, 1))*dr)[::-1])[::-1]
    win, ck, nc, spl = {'b': [], 'c': []}, [0.]*5, 0, []
    c0, c1 = float(rv.get('closure_w_c0', .3)), float(rv.get('closure_w_c1', .6))

    def ramp(g, o):
        t = np.clip((np.maximum(g, o) - c0)/(c1 - c0), 0, 1)
        return t*t*(3 - 2*t)

    def cells(i, g):   # what w needs of shell i, on every g-th cell
        p = {k: x['vet_' + k][::g, ::g, i].astype(float) for k in (
            'jr', 'g1', 'g2', 'g3', 'u1', 'u2', 'u3', 'c1', 'chi', 'kpc')}
        return [p['jr']] + [p['jr']*(p['g%d' % k] - p['u%d' % k]) for k in (1, 2, 3)] + [
            p['jr']*p['c1'], p['chi'], p['chi']*p['kpc']]

    def faces(u, wl):   # w of the x1 (low, high), theta and phi (low) faces; u: 3 shells
        g = [thin(u[k], [dr[i + k - 1] + 0*u[k][0]] + wl) for k in range(3)]
        return [ramp(g[1][0], g[0][0]), ramp(g[1][0], g[2][0]),
                ramp(g[1][1], np.roll(g[1][1], 1, 1)), ramp(g[1][2], np.roll(g[1][2], 1, 0))]
    print('%s cycle %d: shells, cells cut by flux_cone | rebuilt F: rms error r, theta, phi, share '
          'of lateral cells off by > 1e-6 | w check | ring check, ring / F_phi | (b) size | (c) '
          'size six, own | right: (b) own depth (worst fine answer), (c) x1 six own (worst)' % (
              a.vet, x['cycle']))
    for i in np.where((tau > .01) & (tau < 30))[0]:
        g = fac[i]
        v = {k[4:]: x[k][::g, ::g, i].astype(float) for k in x if k.startswith('vet_')}
        th = t0 + (np.arange(v['e'].shape[1]) + .5)*(t1 - t0)/v['e'].shape[1]
        wd = [None, rd[i]*(t1 - t0)/len(th) + 0*v['e'], rd[i]*np.sin(th)[None, :]*(
            float(me['x3max']) - float(me['x3min']))/v['e'].shape[0] + 0*v['e']]
        vel = [h[s][::g, ::g, i].astype(float) for s in ('velx', 'vely', 'velz')]
        chi, J = v['chi'], v['jr']
        out, fl, db, dc, bad = {}, [], [], {'six': [], 'own': []}, []
        eb, ec = {}, {}
        w1 = .5*(v['w1m'] + v['w1p'])
        u = [cells(i + k, g) for k in (-1, 0, 1)]
        wr = faces(u, wd[1:])
        wck = max(rms((p - v[k])[cut]) for p, k in zip(wr, ('w1m', 'w1p', 'w2m', 'w3m')))
        wb = faces([[mean2(p) for p in k] for k in u], [2*mean2(p) for p in wd[1:]])
        wc1 = .5*(wb[0] + wb[1])
        # today's F before flux_cone, which cuts |F| to c E (the solve's, then the state's)
        pt = {k: (v['s%d' % k], v['dv%d' % k], c*v['es']*v['g%d' % k], chi) for k in (1, 2, 3)}
        f0 = [row(w1, dr[i], pt[k], c, q) for k in (1, 2, 3)]
        f0[2] = f0[2] + ring(w1, dr[i], pt[3], c, q)
        cone = np.sqrt(sum(k*k for k in f0)) > c*np.minimum(v['es'], v['e'])*(1 + 1e-13)
        ok = ~cone
        oc = mean2(ok.astype(float)) == 1
        if not per:
            for m in (ok, oc):
                m[:, :2] = m[:, -2:] = False
        # (low faces: both cells)
        ocf = [oc & np.roll(oc, 1, 1), oc & np.roll(oc, 1, 0)]
        er = [rms(f0[k] - v[n], ~cone)/max(rms(v[n], ~cone), 1e-300) for k, n in enumerate(
              ('f1', 'f2', 'f3'))]
        for d, ax in ((1, 1), (2, 0)):
            n = str(d + 1)
            lo = lambda z: np.roll(z, 1, ax)
            fl.append(chi/c*(v['f' + n] - 4/3*vel[d]*v['es']))
            # (c)
            p = pt[d + 1]
            W = {'x1': (w1, dr[i]), 'own': (.5*(v['w%sm' % n] + v['w%sp' % n]), wd[d]),
                 'six': (sum(v['w%d%s' % (k, s)] for k in (1, 2, 3) for s in 'mp')/6, dr[i])}
            F = {k: row(*W[k], p, c, q) for k in W}
            if d == 2:
                rg = {k: ring(*W[k], p, c, q) for k in W}
                F = {k: F[k] + rg[k] for k in W}
                f3 = max(rms(v['f3']), 1e-300)
                rk = rms(rg['x1'] - v.get('ring', rg['x1']))/f3, rms(rg['x1'])/f3
            e = F['x1'] - v['f' + n]
            bad.append(~cone & (abs(e) > 1e-6*rms(v['f' + n], ~cone)))
            for k in dc:
                dc[k].append(chi/c*(F[k] - F['x1']))
            # (b) faces: low side of the cell
            H = (v['hp' + n] + v['hm' + n])*J
            hp, hm = lo(v['hp' + n]*J), v['hm' + n]*J
            t = chi*wd[d]/2
            own = v['rf' + n]
            new = thick(depth(lo(H), H, own, lo(t), t), hp, hm, lo(t), t, own)
            z = v['w%sm' % n]*(new - own)*c
            db.append(chi/c*.5*(z + np.roll(z, -1, ax)))
            # right form, 2x2 coarsened
            C = {k: mean2(s) for k, s in (('chi', chi), ('J', J), ('p', v['hp' + n]*J),
                                          ('m', v['hm' + n]*J))}
            tc, Hc = C['chi']*mean2(wd[d]), C['p'] + C['m']
            up = lo(C['p']) + C['m']
            cf = {'own': up, 'depth': thick(depth(lo(Hc), Hc, up, lo(tc), tc), lo(C['p']),
                                            C['m'], lo(tc), tc, up)}
            sub = (lambda z: .5*(z[::2, ::2] + z[1::2, ::2])) if d == 1 else \
                  (lambda z: .5*(z[::2, ::2] + z[::2, 1::2]))
            wc = wb[d + 1]
            fa = {k: form(k, hp, lo(v['hm' + n]*J), v['hp' + n]*J, hm, own, lo(t), t) for k in FORMS}
            ca = {k: form(k, lo(C['p']), lo(C['m']), C['p'], C['m'], up, lo(tc), tc) for k in FORMS}
            # glowing cell of depth .3-3 beside one below .3, both faces' cells lit and uncut
            tk, tn = 2*np.maximum(t, lo(t)), 2*np.minimum(t, lo(t))
            sr, sl = (v['hp' + n] - v['hm' + n])*J, lo((v['hp' + n] - v['hm' + n])*J)
            lit = np.maximum(sr, sl) > .1*np.mean(sr)
            okf = ok & lo(ok) & lit
            gl = okf & (tk >= .3) & (tk <= 3) & (tn < .3)
            wf, Ht = v['w%sm' % n], np.where(t > lo(t), abs(H)/np.maximum(sr, 1e-300), abs(lo(H))/np.maximum(sl, 1e-300))
            GL.setdefault(i, {})[d] = [(m.sum(), okf.sum()) + tuple(abs(wf*z)[m].sum() for z in (
                fa['own'], fa['depth'], fa['fr'], fa['fr'] - fa['depth'], fa['depth'] - fa['own'], fa['fr'] - fa['own']))
                for m in (okf, gl, gl & (Ht < .1))] + [np.sort((abs(wf*(fa['fr'] - fa['depth']))/np.maximum(sr, sl))[gl])]
            CT.setdefault(i, {})[d] = {k: [rms(wc*ca[k] - sub(v['w%sm' % n]*fa[g]), ocf[d-1]) for g in FORMS] for k in FORMS}
            if d == 1:
                SH[i] = [], []
            ff, e0 = abs(wc*ca['depth']), (wc*ca['depth'] - sub(v['w%sm' % n]*fa['depth']))**2
            z = np.maximum(abs(Hc), abs(lo(Hc)))
            for th, l in ((abs(up) > z, SH[i][0]), (z < .1*np.maximum(C['p'] - C['m'], lo(C['p'] - C['m'])), SH[i][1])):
                l.append((th.mean(), ff[th].sum()/max(ff.sum(), 1e-300),
                          ((wc*(ca['e'] - ca['depth']))**2)[th].sum()/max(((wc*(ca['e'] - ca['depth']))**2).sum(), 1e-300)))
            for k in cf:
                eb[k, d] = [rms(wc*cf[k] - sub(v['w%sm' % n]*f), ocf[d-1]) for f in (own, new)]
            pc = tuple(mean2(s) for s in p)
            wo = .5*(wc + np.roll(wc, -1, ax))
            V = {'x1': (wc1, dr[i]), 'own': (wo, 2*mean2(wd[d]))}
            out[d] = (pc, V, {k: mean2(chi*F[k]) for k in F}, wo)
        six = (2*out[1][1]['x1'][0] + 2*out[1][3] + 2*out[2][3])/6
        for d in (1, 2):
            pc, V, T, _ = out[d]
            V['six'] = (six, dr[i])
            for k in V:
                f = row(*V[k], pc, c, q) + (ring(*V[k], pc, c, q) if d == 2 else 0)
                ec[k, d] = [rms(pc[3]*f - T[m], oc) for m in T]
        fr = np.hypot(*[rms(s, ok) for s in fl])
        sz = [np.hypot(*[rms(s, ok) for s in u])/fr for u in (db, dc['six'], dc['own'])]
        for key, e, s in (('b', eb, sz[0]), ('c', ec, max(sz[1:]))):
            ks = sorted({k for k, _ in e})
            best = [k for k in ks if all(e[k, d][m] < e[o, d][m] for d in (1, 2)
                    for o in ks if o != k for m in range(len(e[k, d])))]
            if s > .01:
                win[key].append(best[0] if best else '-')
        z = lambda e, k: np.hypot(max(e[k, 1]), max(e[k, 2]))
        if w1.max() > 0:   # the ring's terms
            S = split(w1, dr[i], pt[3], c, q, v)
            N = sum(S[k] for k in S if k[-1] != '*')
            rn = []
            for k in ('own', 'six'):
                u = split(*W[k], pt[3], c, q, {})
                rn.append(rms(sum(u[n] for n in u if n[-1] != '*')))
            rn = [k/max(rms(N), 1e-300) for k in rn]
            rn.append(c*q/chi.mean())
            rn.append(rms(N[[0, 1, -2, -1]])/max(rms(N[2:-2]), 1e-300))
            ck[4] = max(ck[4], rms(ring(w1, dr[i], pt[3], c, q) + w1*N)/f3)
            spl.append((i, tau[i], w1.mean(), cone.mean(), rms(N), {k: (
                (S[k]*N).mean()/max((N*N).mean(), 1e-300), rms(S[k])/max(rms(N), 1e-300))
                for k in S}, rn))
        ck = [max(p) for p in zip(ck, (*er, wck, rk[0]))]
        nc += cone.sum()
        print('%4d tau %8.3g w %.2f cut %d | %.1e %.1e %.1e %.4f | %.1e | %.1e %.3f | %.4f | %.4f '
              '%.4f | %.2e %.2e | %.2e %.2e %.2e' % (
                        i, tau[i], w1.mean(), cone.sum(), *er, np.mean(bad[0] | bad[1]),
                        wck, *rk, *sz, z(eb, 'own'), z(eb, 'depth'),
                        z(ec, 'x1'), z(ec, 'six'), z(ec, 'own')))
    print('CONT: coarse form against the fine answers, worst fine answer of own, depth (c56) | of the first five '
          '(theta, phi added), over depth\'s | against the fine answer of own alone | of depth alone')
    for i in CT:
        g = {k: [np.hypot(CT[i][1][k][m], CT[i][2][k][m]) for m in range(len(FORMS))] for k in FORMS}
        if max(g['depth']) > 0:
            print('CONT %4d tau %8.3g' % (i, tau[i]), ' | '.join('  '.join('%s %.3f' % (k, f(g[k])/max(f(g['depth']), 1e-300))
                  for k in FORMS) for f in (lambda z: max(z[:2]), lambda z: max(z[:5]), lambda z: z[0], lambda z: z[1])))
    print('SHARE, coarse faces, theta then phi: of the faces, of |flux| (depth), of the squared difference e - depth, '
          'where (A) |rays\' face sum| > max |H| | (B) max |H| < 0.1 of the half-range sum')
    for i in SH:
        print('SHARE %4d tau %8.3g' % (i, tau[i]), ' | '.join('  '.join('%.3f %.3f %.3f' % q for q in l) for l in SH[i]))
    print('GLOW: lit lateral faces (the larger H+ - H- of the two cells > 0.1 of the shell mean), theta | phi: faces that join a '
          'cell of depth .3-3 to one below .3 (and, after the slash, those whose thicker cell has |H| < .1 of H+ - H-), share of '
          'all lit faces, share of all |w flux| (own sum); there sum |w flux| of depth, fr over own; sum |fr - depth|, |depth - own|, '
          '|fr - own| over sum |own|; |fr - depth| of w flux over H+ - H-: median, 99 %, largest')
    tot = {}
    for i in GL:
        for d in (1, 2):
            for m in range(3):
                tot[d, m] = np.array(GL[i][d][m], float) + tot.get((d, m), 0)
        if GL[i][1][1][0] + GL[i][2][1][0] > 0:
            print('GLOW %4d tau %8.3g' % (i, tau[i]), ' | '.join(glow(GL[i][d][:3], GL[i][d][3]) for d in (1, 2)))
    if GL:
        print('GLOW all shells       ', ' | '.join(glow([tot[d, m] for m in range(3)], np.sort(np.concatenate(
            [GL[i][d][3] for i in GL]))) for d in (1, 2)))
    print('RING: what makes the L_z ring term: share of N (adds up to 1; *: part of the stresses) '
          '/ rms over rms(N) | rms(N) with w of own, six faces over today\'s '
          '| steps F_phi lasts, 1/(c chi h) | rms(N) in the 2 + 2 outer theta rows over the others')
    for i, t, w, cn, n, S, rn in spl:
        print('%4d tau %8.3g w %.2f cut %.2f rms N %.2e | %s | %.2f %.2f | %.2g | %.2f' % (i, t, w, cn, n, '  '.join(
            '%s %.2f / %.2g' % (k, *S[k]) for k in S), *rn))
    good = max(ck[:3]) < 1e-6 and ck[4] < 1e-6 and ck[3] < 1e-3
    print('CHECKS %s: worst shell: F r, theta, phi %.1e %.1e %.1e, ring %.1e (all < 1e-6), w %.1e '
          '(< 1e-3); cells cut %d' % ('PASS' if good else 'FAIL, NO VERDICT', *ck[:3], ck[4], ck[3], nc))
    for k in win if good else ():
        n = len(win[k])
        print('(%s) size > 1 %% in %d shells; winners: %s' % (
            k, n, ', '.join('%s %d' % (s, win[k].count(s)) for s in sorted(set(win[k])))))


if __name__ == '__main__':
    main()
