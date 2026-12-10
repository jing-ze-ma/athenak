#!/usr/bin/env python3
"""f8size.py --vett tests/vet_clean --dump X.hydro_w.N.bin --vet X.vet.M.bin [--tensor X.vet_vet.K.bin]
             [--table T] [--grid G] : size of F8, the radial radiation force a cell misses. Reads only.

Needs lat_chi.py beside it (or in PYTHONPATH). Dumps of ONE cycle (checked). Spherical polar, whole mesh.
  F   = vet_f1, the cell flux that pushes the gas;  Phi = vet_phi1, the mean of the cell's two x1 face fluxes
        (already a CELL value, rad_vet_update.cpp: not averaged again here)
  missing force = chi (Phi - F)/c, positive = the gas gets too little.  Comoving: F' = F - a, Phi' = Phi - a with the
        same a = v_r E + sum_j v_j D_rj E, so Phi' - F' = Phi - F exactly; a enters only the force it is divided by (sum/force).
        Without --tensor D = 1/3 (a = 4/3 v_r E).
  chi = rho kappa_Rosseland(rho, T) at the cell centre, as lat_chi.py;  g = GM/r^2 with the deck's GM (no self-gravity)
Columns: sum/force = sum chi V (Phi-F) / sum chi V Phi', in %;  sum/g = the same sum / sum rho V g;  rms/g = mass-weighted
  rms of the missing acceleration over g;  worst 1 %: |missing|/g that 1 % of the cells exceed, and the share those
  cells have in sum |missing|;  dPhi = median |r^2 Phi(i+1) - r^2 Phi(i-1)|/2 over r^2 |Phi|: change of the flux across
  a cell from dE/dt, heating and sideways light together (not separable in one dump)."""
import argparse, contextlib, io, os, sys
import numpy as np
p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
for k in ('vett', 'dump', 'vet'): p.add_argument('--' + k, required=True)
for k in ('tensor', 'table', 'grid'): p.add_argument('--' + k)
a = p.parse_args()
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lat_chi as L
with contextlib.redirect_stdout(io.StringIO()):
    h, deck, tab, rf, _, tu, du, ku, gm1 = L.load(a)
import vett
v = vett.read_bin(a.vet)
if v['cycle'] != h['cycle']: sys.exit('FATAL: cycles differ: hydro %d, vet %d' % (h['cycle'], v['cycle']))
if 'vet_phi1' not in v: sys.exit('FATAL: no vet_phi1 in ' + a.vet)
rv, pb, me = deck.get('rad_vet') or deck['rad_m1'], deck['problem'], deck['mesh']
c = float(rv.get('c_light', 2.99792458e10))
gm = float(pb.get('star_gm') or pb.get('he_gm') or 0)
if not gm: sys.exit('FATAL: no star_gm in the deck')
G = lambda d, k: d[k].astype(np.float64)
d = G(h, 'dens'); nk, nj, ni = d.shape
if v['vet_e'].shape != d.shape: sys.exit('FATAL: shapes differ')
dr = np.diff(rf); rc = 0.5*(rf[1:] + rf[:-1])
tf = np.linspace(float(me['x2min']), float(me['x2max']), nj + 1)
vol = (np.diff(rf**3)/3)[None, None, :]*np.abs(np.diff(np.cos(tf)))[None, :, None]
chi = d*ku*L.kappa(tab, gm1*G(h, 'eint')/d*tu, d*du)
t = chi*dr
T = np.cumsum(t[..., ::-1], -1)[..., ::-1] - 0.5*t           # the column's own depth, cell centre
wl = vol[0, :, 0]/vol[0, :, 0].sum()
ts = np.einsum('kji,j->i', t, wl)/nk; Ts = np.cumsum(ts[::-1])[::-1] - 0.5*ts   # shell mean
E, F, P = G(v, 'vet_e'), G(v, 'vet_f1'), G(v, 'vet_phi1')
if a.tensor:
    w = vett.read_bin(a.tensor)
    if w['cycle'] != h['cycle']: sys.exit('FATAL: cycle of the tensor differs')
    nm = [[q for q in w if q.endswith(s)] for s in ('11', '12', '13')]
    if not all(len(q) == 1 for q in nm): sys.exit('FATAL: tensor names ' + str([q for q in w if 'vet' in q]))
    adv = G(h, 'velx')*(1 + G(w, nm[0][0])) + G(h, 'vely')*G(w, nm[1][0]) + G(h, 'velz')*G(w, nm[2][0])
else:
    adv = 4/3*G(h, 'velx')
Pc = P - adv*E
miss = chi*(P - F)/c*vol; force = chi*Pc/c*vol; weight = d*vol*gm/rc**2
m_g = chi*(P - F)/c/(d*gm/rc**2); mass = d*vol
q = rc**2*P; dP = np.full(d.shape, np.nan)
dP[..., 1:-1] = np.abs(q[..., 2:] - q[..., :-2])/2/np.maximum(np.abs(q[..., 1:-1]), 1e-300)
print('%s cycle %d t %.5e s  %d x %d x %d  opacity form %s, face_pressure_lat %s  a with D = %s' % (
      os.path.basename(a.dump), h['cycle'], h['time'], ni, nj, nk, rv.get('face_opacity_x1', 'harmonic (not named)'),
      rv.get('face_pressure_lat', 'mean (not named)'), 'the dump' if a.tensor else '1/3'))
HEAD = '%-32s %10s %8s %9s %8s %8s %9s %7s %6s' % ('', 'cells', 'of all%', 'sum/force%', 'sum/g%', 'rms/g%', 'worst1%/g%', 'share%', 'dPhi%')
good = np.zeros(d.shape, bool); good[..., 1:-1] = True       # (both x1 neighbours)
def row(name, s, base=None):
    s = s & good; n = int(s.sum())
    if n == 0: print('%-32s %10d' % (name, 0)); return
    x, y = miss[s], np.abs(m_g[s]); o = np.sort(y)[max(0, int(np.ceil(0.99*n)) - 1)]; k = y >= o
    extra = '' if base is None else '  %+.4f' % (100*x.sum()/base)
    print('%-32s %10d %8.3f %+10.3f %+8.3f %8.3f %9.2f %7.1f %6.2f%s' % (name, n, 100*n/d.size, 100*x.sum()/force[s].sum(),
          100*x.sum()/weight[s].sum(), 100*np.sqrt((mass[s]*y**2).sum()/mass[s].sum()), 100*o,
          100*np.abs(x[k]).sum()/max(np.abs(x).sum(), 1e-300), 100*np.nanmedian(dP[s]), extra))
print('\nBY SHELL-MEAN DEPTH\n' + HEAD)
ED = [1e-3, 1e-2, .1, 1, 10, 30, 100, 1e3, 1e4, 1e6]
for lo, hi in list(zip(ED[:-1], ED[1:])) + [(.1, 30), (.01, 1e3)]:
    row('depth %g - %g' % (lo, hi), np.broadcast_to((Ts > lo) & (Ts <= hi), d.shape))
band = (T > .01) & (T <= 1e4); phot = (T > .1) & (T <= 30); base = force[phot & good].sum()
print('\nCELLS AT A CLIFF, column\'s own depth 0.01 - 1e4 (band: %.1f %% of all cells)\n' % (100*band.mean()) +
      'last column: their missing force in % of the whole force at own depth 0.1 - 30\n' + HEAD)
row('all cells of the band', band, base)
row('own depth 0.1 - 30', phot, base)
for A, B in ((3, .3), (1, .1)):
    for nm, up in (('thin gas outside', True), ('thin gas inside', False)):
        lo, hi = t[..., :-1], t[..., 1:]
        f = ((lo > A) & (hi < B)) if up else ((hi > A) & (lo < B))      # face between i and i+1
        op, th = np.zeros(d.shape, bool), np.zeros(d.shape, bool)
        op[..., :-1], th[..., 1:] = (f, f) if up else (False, False)
        if not up: op[..., 1:], th[..., :-1] = f, f
        print('  > %g beside < %g, %s: in %.2f %% of the columns' % (A, B, nm, 100*(f & (band[..., :-1] | band[..., 1:])).any(-1).mean()))
        for s, l in ((op, 'opaque cell'), (th, 'thin cell')):
            s = s & band; row('    ' + l, s, base)
            for x0, x1 in ((.01, 30), (30, 1e3), (1e3, 1e4)):
                z = s & (T > x0) & (T <= x1)
                if z.any(): row('      at depth %g - %g' % (x0, x1), z, base)
            if s.any(): print('%36sdepth 10 | 50 | 90 %% of them: %s;  F/Phi (force-weighted) %.3f' % ('', ' | '.join('%.3g' % z for z in np.percentile(T[s], (10, 50, 90))), (chi*vol*F)[s].sum()/(chi*vol*P)[s].sum()))
print('\nLEFT OUT: cells whose F the flux cap or the L_z ring changed are counted as they are; the lateral force.')
