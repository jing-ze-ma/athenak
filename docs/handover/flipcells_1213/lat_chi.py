#!/usr/bin/env python3
"""The rays' lateral mean of chi on an evolved star dump (PHOTFORCE, average audit 2).

The rays take chi between lateral cells as exp(linear in ln chi), plain where max/min chi of
the four cells exceeds 4; energy flux and force use each cell's own chi.
RULE (posted before the first number): MISMATCH if, in a shell at tau 0.1-30, the shell-mean
chi is off by more than 1 % AND plain interpolation is closer to the truth (the same state
coarsened 2x laterally, rms error at the fine cells).

  python3 lat_chi.py DUMP.hydro_w.NNNNN.bin --vett DIR [--table FILE] [--grid FILE]

Reads only.  gamma, temp_unit_kelvin (which holds mu), units, boundaries and the table's
name come from the deck inside the dump.  --vett: a code tree's tests/vet_clean.  --table:
a copy of the deck's star_opac_table where that path does not exist; another file name or
an unknown content (md5) is refused.  --grid: the run's *.x1grid.txt, only for a dump
without its own x1 faces (default: the one in the run directory).
Self test: bsg, cycle 25288: -8.468e-03 at shell 166, plain closer in 19 of 19 shells.
"""
import argparse
import glob
import hashlib
import os
import sys

import numpy as np

MD5 = {'rosseland_mesakap_gs98_x0.70_z0.02.txt': 'd81b7a468b0d9470a09fd43ef03273d5',
       'rosseland_mesakap_gs98_x0.70_z0.008.txt': '7fa97c20db4cbe151279fc4f219605c1'}


def header_deck(path, vett):
    with open(path, 'rb') as fp:
        fp.readline()
        for _ in range(int(fp.readline().split(b'=')[-1]) + 1):
            fp.readline()   # (parameters, number and names of the variables)
        return vett.parse_deck_text(fp.read(int(fp.readline().split(b'=')[-1])).decode())


def read_table(path):
    with open(path, 'rb') as fp:
        raw = fp.read()
    ln = raw.decode().splitlines()
    head = [s for s in ln if s.startswith('#')]
    g = head[[('nT nD' in s) for s in head].index(True) + 1][1:].split()
    k = np.array([float(s) for s in ln if s.strip() and not s.startswith('#')])
    return (int(g[0]), int(g[1]), *map(float, g[2:6]),
            k.reshape(int(g[0]), int(g[1])), hashlib.md5(raw).hexdigest())


def kappa(tab, t, d):   # as VetTableOpacity: bilinear in the logs, clamped at the edges
    n, m, x0, dx, y0, dy, k = tab[:7]
    x = np.clip((np.log10(t) - x0)/dx, 0, n - 1)
    y = np.clip((np.log10(d) - y0)/dy, 0, m - 1)
    i, j = np.minimum(x.astype(int), n - 2), np.minimum(y.astype(int), m - 2)
    u, v = x - i, y - j
    return 10**((1 - u)*((1 - v)*k[i, j] + v*k[i, j + 1]) +
                u*((1 - v)*k[i + 1, j] + v*k[i + 1, j + 1]))


def interp(q, ok, oj, per):   # (plain, the rays') chi at offsets ok, oj from the centres
    c = np.stack([np.roll(q, (-a, -b), (0, 1)) for a in (0, 1) for b in (0, 1)])
    c = c[:, :None if per[0] else -1, :None if per[1] else -1]
    w = np.array([(1-ok)*(1-oj), (1-ok)*oj, ok*(1-oj), ok*oj])[:, None, None]
    lin = (w*c).sum(0)
    return lin, np.where(c.max(0) > 4*c.min(0), lin, np.exp((w*np.log(c)).sum(0)))


def load(a):
    """dump, deck, table, x1 faces, lateral factor per shell, units of the arguments a"""
    sys.path.insert(0, a.vett)
    import vett
    deck = header_deck(a.dump, vett)
    pb = deck['problem']   # (rad_m1, he_opac_table: the names before 2026-11-24)
    rv = deck.get('rad_vet') or deck['rad_m1']
    hy, me = deck.get('hydro') or deck['mhd'], deck['mesh']
    if rv.get('opacity', 'table') != 'table':
        sys.exit('FATAL: the deck has opacity = ' + rv['opacity'])
    if hy.get('eos') not in ('ideal', 'general') or \
       (hy['eos'] == 'general' and hy.get('general_eos', 'gamma') != 'gamma'):
        sys.exit('FATAL: T = (gamma - 1) e/rho does not hold for this deck\'s EOS')
    want = pb.get('star_opac_table') or pb['he_opac_table']
    path = a.table or want
    base = os.path.basename(want)
    if os.path.basename(path) != base:
        sys.exit('FATAL: the deck uses %s, not %s' % (base, os.path.basename(path)))
    if not os.path.exists(path):
        sys.exit('FATAL: no table %s: give a copy with --table' % path)
    tab = read_table(path)
    if MD5.get(base) != tab[7]:
        sys.exit('FATAL: %s: md5 %s, expected %s' % (path, tab[7], MD5.get(base)))
    h = vett.read_bin(a.dump)
    n1 = h['dens'].shape[2]
    if '_x1f' in h:
        rf, src = np.array(h['_x1f'], float), 'dump'
    else:
        run = os.path.join(os.path.dirname(os.path.abspath(a.dump)), '..')
        g = [a.grid] if a.grid else glob.glob(os.path.join(run, '*.x1grid.txt'))
        if len(g) != 1:
            sys.exit('FATAL: %d x1grid files found: give --grid' % len(g))
        src = g[0]
        with open(src) as fp:
            i0 = int(fp.readline().split('is =')[1].split()[0])
            x = [float(s.split()[1]) for s in fp if len(s.split()) == 4]
        rf = np.array(x[i0:i0 + n1 + 1])
    if len(rf) != n1 + 1 or abs(rf[0]/float(me['x1min']) - 1) > 1e-6 or \
       abs(rf[-1]/float(me['x1max']) - 1) > 1e-6:
        sys.exit('FATAL: the x1 faces (%s) do not fit the deck' % src)
    if 'layer_f' in me and '_rows' not in h:
        sys.exit('FATAL: a layered dump needs a newer vett.py')
    f = np.ones(n1, int)   # (a layered mesh: each shell on its own cells)
    for q in h.get('_rows', []):
        f[q['i0']:q['i0'] + q['dens'].shape[2]] = q['f']
    tu, du, ku = [float(rv.get(k, 1)) for k in ('temp_unit_kelvin', 'rho_unit_cgs',
                                                'kappa_unit')]
    if 'temp_unit_kelvin' not in rv:
        sys.exit('FATAL: no temp_unit_kelvin in the deck')
    gm1 = float(hy['gamma']) - 1
    print('table %s md5 ok\nx1 faces: %s' % (path, src))
    return h, deck, tab, rf, f, tu, du, ku, gm1


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('dump')
    ap.add_argument('--vett', required=True)
    ap.add_argument('--table')
    ap.add_argument('--grid')
    a = ap.parse_args()
    h, deck, tab, rf, f, tu, du, ku, gm1 = load(a)
    n1, per = len(rf) - 1, [deck['mesh'].get('ix%d_bc' % d) == 'periodic' for d in (3, 2)]
    print('dump %s cycle %d time %.6e; gamma - 1 %.6f, temp_unit_kelvin %.10e; periodic x3, '
          'x2: %s' % (a.dump, h['cycle'], h['time'], gm1, tu, per))
    res, cm, out = [], np.zeros(n1), 0
    off = (.125, .375, .625, .875)
    for i in range(n1):
        d = h['dens'][::f[i], ::f[i], i].astype(float)
        t = gm1*h['eint'][::f[i], ::f[i], i]/d*tu
        lt, ld = np.log10(t), np.log10(d*du)
        out += ((lt < tab[2]) | (lt > tab[2] + (tab[0] - 1)*tab[3]) | (ld < tab[4]) |
                (ld > tab[4] + (tab[1] - 1)*tab[5])).sum()
        chi = d*ku*kappa(tab, t, d*du)
        cm[i] = chi.mean()
        s = np.array([[z.mean() for z in interp(chi, ok, oj, per)]
                      for ok in off for oj in off]).sum(0)
        cc = .25*(chi[::2, ::2] + chi[1::2, ::2] + chi[::2, 1::2] + chi[1::2, 1::2])
        tr = chi[1::2, 1::2][:None if per[0] else -1, :None if per[1] else -1]
        e = [np.sqrt(((p - tr)**2).mean())/tr.mean() for p in interp(cc, .25, .25, per)]
        res.append((s[1]/s[0] - 1, e[0], e[1], d.std()/d.mean()))
    res = np.array(res)
    tau = np.cumsum((cm*np.diff(rf))[::-1])[::-1]
    print('cells outside the table: %d' % out)
    print('shell r tau lateral_factor rho_rms chi_bias rms_plain rms_rays (tau 0.01-100)')
    for i in np.where((tau > .01) & (tau < 100))[0]:
        print('%4d %.5e %9.3g %d %6.2f %10.3e %.4f %.4f' %
              (i, rf[i], tau[i], f[i], res[i, 3], *res[i, :3]))
    s = np.where((tau > .1) & (tau < 30))[0]
    if not len(s) or not np.isfinite(res[s]).all():
        sys.exit('FATAL: no shells at tau 0.1-30, or values not finite')
    b, pl = res[s, 0], res[s, 1] < res[s, 2]
    w = np.abs(b).argmax()
    print('tau 0.1-30, %d shells: worst chi bias %.3e at shell %d (tau %.3g); plain closer '
          'in %d of %d; off by > 1 %% in %d, both in %d' %
          (len(s), b[w], s[w], tau[s[w]], pl.sum(), len(s), (np.abs(b) > .01).sum(),
           ((np.abs(b) > .01) & pl).sum()))
    print('RULE: ' + ('MISMATCH' if ((np.abs(b) > .01) & pl).any() else 'OK'))


if __name__ == '__main__':
    main()
