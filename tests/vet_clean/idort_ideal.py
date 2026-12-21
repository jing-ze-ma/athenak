#!/usr/bin/env python3
"""idort_ideal.py RUNDIR shadow|beams [K]: the IDEAL cell-mean solver of the idort
shadow / beams decks, scored by run_tests.py's own harness (t_idort_shadow's L1 against
shadow_exact, t_idort_beams' lum_top against beams_exact), for the references' bounds
(USER 12-20: the bounds come from the perfect solver's own sensitivity, never from our
code's values; the rule of geo_graze, graze_ideal.py).

The ideal sees what the code sees: the staircase of the cells' gas (the pgen's centre
values: rho of VetShadowRho, T = 1/rho, chi = rho^5.5, emission chi a T^4 = rho^1.5)
and the beams at the angles the code snapped them to (RUNDIR's run.log).  Its E is the
exact cell mean of the formal solution:
  beams: each beam attenuated along its straight ray from x1min (path 1/mu1 per unit
    x1 of the code's 3-D ray, an out-of-plane mu3 included), averaged over K x K
    jittered strata of the cell (seeded), the optical depth from a table on 8192 x
    4096 (x, entry height) nodes of the staircase, linear between nodes;
  thermal (shadow only): E_th = 1/(4 pi) int dphi int dl eta 2 Ki1(tau_p) (the polar
    angle integrated exactly: Ki1 the Bickley function), marched back from the cell
    centre at dl = 1/512 to tau_p 10 or the x1 faces (no light enters but the beams).
Perturbations (its sensitivity): strata seeds 0..2, the beam angles tilted by
+-0.01 deg, float32 storage.  beams: the column sum of exact cell means of straight
beams is analytic (see main), so only float32 storage perturbs it.  Prints one line per member and the spread."""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import run_tests as RT  # noqa: E402
import vett  # noqa: E402


def gas(d):
    """the staircase: x1, x2 centres, chi and eta per cell (x2 rows, x1 columns)"""
    x1, x2, _ = vett.cell_centres(d)
    q = vett.parse_deck_text(open(os.path.join(d, 'in.athinput')).read())['problem']
    ax, ay, dl, r0, rt = (float(q['shadow_' + k])
                          for k in ('ax', 'ay', 'delta', 'rho0', 'ratio'))
    x0, y0 = float(q.get('shadow_x0', 0.0)), float(q.get('shadow_y0', 0.0))
    X, Y = np.meshgrid(x1, x2)
    dd = ((X - x0)/ax)**2 + ((Y - y0)/ay)**2
    if q.get('shadow_dsq', 'false').strip() not in ('true', '1'):
        dd = np.sqrt(dd)
    ex = dl*(dd - 1.0)
    w = np.where(ex > 60.0, 0.0, 1.0/(1.0 + np.exp(np.minimum(ex, 60.0))))
    rho = r0*(1.0 + (rt - 1.0)*w)
    return x1, x2, rho**5.5, rho**1.5


def lookup(f, x1, x2, x, y):
    """the staircase's value of cell array f at points (x, y); y periodic"""
    dx, dy = x1[1] - x1[0], x2[1] - x2[0]
    i = np.clip(np.floor((x - (x1[0] - 0.5*dx))/dx).astype(int), 0, len(x1) - 1)
    j = np.floor((y - (x2[0] - 0.5*dy))/dy).astype(int) % len(x2)
    return f[j, i]


def beam_cells(d, chi, x1, x2, ang_shift, K, seed):
    """cell means of the beams (K x K jittered strata), attenuated by chi (None: none)"""
    p = RT.mesh_of(d)
    x1a, x1b, x2a = float(p['x1min']), float(p['x1max']), float(p['x2min'])
    L = float(p['x2max']) - x2a
    dx, dy = x1[1] - x1[0], x2[1] - x2[0]
    rng = np.random.default_rng(seed)
    o = (np.arange(K) + rng.random((len(x2), len(x1), 2, K, K)))/K - 0.5
    # points (j, i, a, b): x = x1_i + (a-stratum) dx, y = x2_j + (b-stratum) dy
    xs = x1[None, :, None, None] + o[..., 0, :, :]*dx
    ys = x2[:, None, None, None] + o[..., 1, :, :]*dy
    E = np.zeros((len(x2), len(x1)))
    nx, ny = 8192, 4096
    xn = np.linspace(x1a, x1b, nx + 1)
    yn = x2a + np.arange(ny)*L/ny
    for (e, ang, y0, y1), m1 in zip(RT.beam_list(d), beam_mu1(d)):
        a = np.radians(ang + ang_shift)
        t = np.tan(a)
        # (the path per unit x1 of the code's 3-D ray: 1/mu1, an out-of-plane mu3 included)
        cq = m1 if m1 is not None else np.cos(a)
        yent = (ys - (xs - x1a)*t - x2a) % L + x2a   # entry height at x1min
        inb = ((yent - y0) % L) < (y1 - y0)
        if chi is None:
            E += e*inb.mean(axis=(2, 3))
            continue
        # tau(x, entry height) on nodes: cumulative trapezoid of the staircase
        tau = np.zeros((ny, nx + 1))
        for c0 in range(0, ny, 512):
            ye = yn[c0:c0 + 512, None]
            k = lookup(chi, x1, x2, xn[None, :] + 0.0*ye, ye + (xn[None, :] - x1a)*t)
            tau[c0:c0 + 512, 1:] = np.cumsum(0.5*(k[:, 1:] + k[:, :-1]), axis=1) * \
                (xn[1] - xn[0])/cq
        fx = (xs - x1a)/(xn[1] - xn[0])
        i0 = np.clip(np.floor(fx).astype(int), 0, nx - 1)
        wx = fx - i0
        fy = (yent - x2a)/(L/ny)
        j0 = np.floor(fy).astype(int) % ny
        wy = fy - np.floor(fy)
        j1 = (j0 + 1) % ny
        tt = ((1 - wx)*((1 - wy)*tau[j0, i0] + wy*tau[j1, i0]) +
              wx*((1 - wy)*tau[j0, i0 + 1] + wy*tau[j1, i0 + 1]))
        E += e*(inb*np.exp(-tt)).mean(axis=(2, 3))
    return E


def beam_mu1(d):
    """mu1 of the ray each beam was snapped to (run.log), else None"""
    import re
    lg = open(os.path.join(d, 'run.log')).read()
    m = dict(re.findall(r'implicit_beam(\d+): .*\(mu1 mu2 mu3\) = \((\S+) ', lg))
    return [float(m[str(b)]) if str(b) in m else None for b in range(len(RT.beam_list(d)))]


def ki1_table():
    u = (np.arange(4000) + 0.5)*(0.5*np.pi)/4000
    tg = np.concatenate(([0.0], np.geomspace(1e-6, 60.0, 3000)))
    k = np.array([np.exp(-v/np.cos(u)).sum()*(0.5*np.pi)/4000 for v in tg])
    return tg, k


def thermal(d, chi, eta, x1, x2, nphi=128, h=1.0/512, taumax=10.0):
    p = RT.mesh_of(d)
    x1a, x1b = float(p['x1min']), float(p['x1max'])
    tg, kt = ki1_table()
    X, Y = np.meshgrid(x1, x2)
    X, Y = X.ravel(), Y.ravel()
    E = np.zeros(X.size)
    nl = int(np.ceil(taumax/max(chi.min(), 1e-3)/h)) + 1
    nl = min(nl, int(np.ceil(4.0/h)))
    for f in (np.arange(nphi) + 0.5)*2*np.pi/nphi:
        cx, cy = np.cos(f), np.sin(f)
        tau = np.zeros(X.size)
        acc = np.zeros(X.size)
        alive = np.ones(X.size, bool)
        for k in range(nl):
            ll = (k + 0.5)*h
            x, y = X - ll*cx, Y - ll*cy
            alive &= (x > x1a) & (x < x1b) & (tau < taumax)
            if not alive.any():
                break
            c = lookup(chi, x1, x2, x, y)
            e = lookup(eta, x1, x2, x, y)
            tm = tau + 0.5*c*h                 # (mid-step optical depth)
            acc += np.where(alive, e*2.0*np.interp(tm, tg, kt)*h, 0.0)
            tau += c*h
        E += acc*(2*np.pi/nphi)
    return (E/(4*np.pi)).reshape(len(x2), len(x1))


def main(d, kind, K=8):
    out = []
    if kind == 'shadow':
        x1, x2, chi, eta = gas(d)
        Ex = RT.shadow_exact(d)
        Eth = thermal(d, chi, eta, x1, x2)
        print('thermal: max %.4g mean %.4g; L1 of E_th alone %.5f' % (
            Eth.max(), Eth.mean(), Eth.sum()/Ex.sum()), flush=True)
        for seed in (0, 1, 2):
            for sh in (0.0, 0.01, -0.01):
                E = beam_cells(d, chi, x1, x2, sh, K, seed) + Eth
                for f32 in (False, True):
                    Ee = E.astype(np.float32).astype(float) if f32 else E
                    v = RT.l1(Ee, Ex)
                    out.append(v)
                    print('seed %d tilt %+.2f f32 %d L1 %.5f' % (seed, sh, f32, v),
                          flush=True)
        print('L1 min %.5f max %.5f spread %.5f' % (min(out), max(out),
                                                     max(out) - min(out)))
    else:
        # straight beams in vacuum: a column's sum of exact cell means is the beams'
        # x2 widths (any angle, any tilt, x2 periodic), so the ideal's third row below
        # x1max is sum_b E_b (y1 - y0)/dx2 exactly; its sensitivity is float32 storage
        x2 = vett.cell_centres(d)[1]
        Ex = RT.beams_exact(d)
        row = sum(e*(y1 - y0) for e, _, y0, y1 in RT.beam_list(d))/(x2[1] - x2[0])
        for f32 in (False, True):
            r = float(np.float32(row)) if f32 else row
            lt = r/float(Ex[:, -3].sum())
            out.append(lt)
            print('f32 %d lum_top %.6f' % (f32, lt))
        print('lum_top min %.6f max %.6f largest |-1| %.6f' % (
            min(out), max(out), max(abs(v - 1.0) for v in out)))

if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2], *(int(a) for a in sys.argv[3:]))
