#!/usr/bin/env python3
"""STUDY: reads VET_BUDGET's files (src/rad_vet/io/rad_vet_budget.cpp).
budget.py DIR [k,j,i ...]: the checks over all cells; per cell named, its budget per cycle."""
import glob
import sys
import numpy as np

G = 1.0 - 0.5**0.5   # sdirk2
FN = ['x1 lo', 'x1 hi', 'x2 lo', 'x2 hi', 'x3 lo', 'x3 hi']
PART = ['diff', 'h+', 'h-', 'mem', 'aE', 'beta', 'donor', 'expl']   # of a face's flux
SG = np.array([1., -1., 1., -1., 1., -1.])   # + = into the cell


def load(d):
    r = np.concatenate([np.fromfile(f).reshape(-1, 168) for f in
                        sorted(glob.glob(d + '/vet_budget.r.*'))])
    g = np.concatenate([np.fromfile(f).reshape(-1, 16) for f in
                        sorted(glob.glob(d + '/vet_budget.g.*'))])
    R, S = {}, {}   # (a retried cycle: the last attempt stays)
    for v in r:
        R[tuple(v[1:6].astype(int))] = v
    for v in g:
        S[(int(v[1]), int(v[0]), int(v[2])) + tuple(v[3:6].astype(int))] = v
    return R, S


def rad(v):
    """one write-back: face parts (6, 8) as energy into the cell, checks"""
    f = v[26:164].reshape(6, 23)
    a = v[13]*SG*f[:, 0]   # h A/V
    p = a[:, None]*f[:, [5, 6, 7, 8, 9, 10, 11, 12]]
    phi = a*f[:, 1]
    sc = abs(v[6]) + abs(v[7]) + abs(v[8])
    c = [np.abs(p.sum(1) - phi).max()/sc, abs(phi.sum() + v[14])/sc,
         abs(v[13]*(v[18] + v[19]) + v[16] - v[21])/sc]
    return p, phi, f, c


def cycle(R, S, n, c):
    """the cycle's terms of gas + radiation energy (cell c), or None"""
    s = {(t, q): S.get((n, t, q) + c) for t in (1, 2, 3, 4, 5, 7, 8, 100) for q in (1, 2)}
    a, b, pay = S.get((n, 0, 0) + c), S.get((n, 9, 0) + c), S.get((n, 10, 0) + c)
    r1, r2 = R.get((n, 2) + c), R.get((n, 3) + c)
    if r1 is None or r2 is None or b is None or any(v is None for v in s.values()):
        return None
    def u(v): return v[10] + v[11]
    def heat(v): return u(v) - 0.5*(v[7]**2 + v[8]**2 + v[9]**2)/v[6] - v[6]*v[14]
    p1, f1, F1, c1 = rad(r1)
    p2, f2, F2, c2 = rad(r2)
    o = {'R1': p1, 'R2': p2, 'F1': F1, 'F2': F2, 'chk': np.maximum(c1, c2)}
    o['parts'] = (1 - G)/G*p1 + p2
    h = [s[100, q][9:15] for q in (1, 2)]
    hc = [abs(s[2, q][10] - s[100, q][6]*s[1, q][10] - s[100, q][7]*s[1, q][15] -
              h[q-1].sum()) for q in (1, 2)]
    o['gas flux'] = 0.5*h[0] + h[1]
    o['gas source + c2p'] = 0.5*(s[3, 1][10] - s[2, 1][10]) + s[3, 2][10] - s[2, 2][10]
    # what the write-back took beside h div Phi: the limiter of Phi, the raises to the
    # floor and what the column paid; the reference work is E's alone, not in the slopes
    w1 = (1 - G)/G
    o['Phi limiter'] = w1*(r1[14] - r1[16]) + r2[14] - r2[16]
    o['floor raises'] = w1*r1[21] + r2[21]
    col = [v[24] - v[17] + v[25] - v[23] for v in (r1, r2)]
    o['column raises'] = w1*col[0] + col[1]
    o['reference work'] = -(0.5*(r1[7] + r1[13]*r1[18] - r1[17]) +
                            (r2[7] + r2[13]*r2[18] - r2[17]))
    o['increment limiter'] = sum((0.5, 1.)[q-1]*(s[5, q][12] + s[5, q][13] - s[4, q][12] -
                                                 s[4, q][13]) for q in (1, 2))
    o['stage-1 increment'] = 0.5*(s[4, 1][12] + s[4, 1][13])
    o['after solve'] = 0.5*(u(s[8, 1]) - u(s[3, 1]) - (r1[24] - r1[7] + s[5, 1][12]) -
                            (r1[19]*r1[13] + s[5, 1][13] + r1[25] - r1[23])) + \
        u(s[8, 2]) - u(s[7, 2])
    o['floor payment'] = u(pay) - u(s[8, 2])
    o['rest of cycle'] = u(b) - u(pay) + u(s[1, 1]) - u(a)
    o['dU'] = u(b) - u(a)
    sc = heat(a)
    tot = o['parts'].sum() + o['gas flux'].sum() + sum(o[k] for k in (
        'gas source + c2p', 'Phi limiter', 'reference work', 'column raises',
        'floor raises', 'increment limiter', 'stage-1 increment', 'after solve', 'floor payment',
        'rest of cycle'))
    o['chk'] = np.append(o['chk'], [max(hc)/sc, abs(tot - o['dU'])/sc])
    # heat (eint + E): the radiation's fluxes, the kinetic energy it gave, all the rest
    o['heat'] = (heat(a), heat(b))
    o['work'] = -((1 - G)/G*(r1[19]*r1[13] - r1[20]) + r2[19]*r2[13] - r2[20])
    o['E'] = (a[11], r1[24], r2[24], b[11])
    o['T'] = r2[9]
    return o


if __name__ == '__main__':
    R, S = load(sys.argv[1])
    cells = sorted({k[2:] for k in R})
    cyc = sorted({k[0] for k in R})
    m, at, nn = np.zeros(5), [None]*5, 0
    big = {}   # (how large each term gets, so what the checks have seen)
    for n in cyc:
        for c in cells:
            o = cycle(R, S, n, c)
            if o is None:
                continue
            nn += 1
            for k in ('Phi limiter', 'floor raises', 'column raises', 'increment limiter',
                      'reference work', 'floor payment', 'work', 'gas source + c2p'):
                big[k] = max(big.get(k, 0.0), abs(o[k])/o['heat'][0])
            for q, k in enumerate(PART):
                big[k] = max(big.get(k, 0.0), np.abs(o['parts'][:, q]).max()/o['heat'][0])
            big['w'] = max(big.get('w', 0.0), o['F2'][:, 2].max())
            for q in range(5):
                if not o['chk'][q] <= m[q]:
                    m[q], at[q] = o['chk'][q], tuple(int(z) for z in (n,) + c)
    print('%d cells, cycles %d-%d, %d budgets; worst, over the heat of the cell:' % (
        len(cells), cyc[0], cyc[-1], nn))
    for q, t in enumerate(('face parts - Phi', 'faces - h div Phi', 'E + gas + h div Phi',
                           'hydro update', 'whole cycle')):
        print('  %-20s %.1e at %s' % (t, m[q], at[q]))
    print('largest terms, same unit: ' + ', '.join('%s %.1e' % z for z in big.items()))
    for a in sys.argv[2:]:
        c = tuple(int(v) for v in a.split(','))
        print('cell', c, ': change of heat (eint + E), and its terms, erg/cm3 per cycle')
        print('cycle     heat      dheat |' + ''.join('%10s' % f for f in FN) +
              ' |' + ''.join('%10s' % p for p in PART) + ' |   work   limit+raise  gas+rest')
        for n in cyc:
            o = cycle(R, S, n, c)
            if o is None:
                continue
            p = o['parts']
            lm = o['Phi limiter'] + o['column raises'] + o['floor raises'] + o['increment limiter'] + \
                o['floor payment']
            dh = o['heat'][1] - o['heat'][0]
            print('%5d %9.3e %10.2e |' % (n, o['heat'][0], dh) +
                  ''.join('%10.2e' % v for v in p.sum(1)) + ' |' +
                  ''.join('%10.2e' % v for v in p.sum(0)) +
                  ' |%10.2e %10.2e %10.2e' % (o['work'], lm,
                                              dh - p.sum() - o['work'] - lm))
        print('its faces in the second stage, fluxes / c (+ = along the axis); H, fr: rays')
        print('cycle face     w  g+     g-     E        E_nb     tau_nb/dx Phi       diff'
              '      stream    donor+expl fr        by depth  H        H_nb     C1   C1_nb')
        for n in cyc:
            v = R.get((n, 3) + c)
            if v is None:
                continue
            f, cl = rad(v)[2], 2.99792458e10
            for q in range(6):
                a = f[q]
                e = (a[4], v[6]) if q % 2 == 0 else (v[6], a[4])
                g = [a[6 + s]/(a[2]*cl*e[s]) if a[2] > 0 else 0.0 for s in (0, 1)]
                print('%5d %s %.3f %.3f %.3f' % (n, FN[q], a[2], g[0], g[1]) +
                      ''.join(' %.2e' % z for z in (
                          v[6], a[4], a[16], a[1]/cl, a[5]/cl, (a[6] + a[7])/cl,
                          (a[11] + a[12])/cl, a[15], a[21], v[164 + q//2], a[17])) +
                      ' %.2f %.2f' % (v[167], a[22]))
