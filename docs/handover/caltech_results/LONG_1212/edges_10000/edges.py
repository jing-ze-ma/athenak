# edges.py: the 66 E edge cells of BSGF in window 10000-10064 + T9NF contrast (read only).
import argparse, contextlib, glob, io, os, re, sys
import numpy as np
VD = '/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'
sys.path[:0] = [VD, '/resnick/scratch/jingze/flipcells_1212']
import vett, lat_chi as L
OUT = '/resnick/scratch/jingze/long_1212/edges_10000/'
RUNS = '/resnick/scratch/jingze/long_1212/runs/'
LN9 = np.log(9.)


def cyc(p):
    return int(re.search(rb'cycle=\s*(\d+)', open(p, 'rb').read(4096))[1])


def find(run, base, var, c):
    fs = [p for p in sorted(glob.glob('%s%s/bin/%s.%s.*.bin' % (RUNS, run, base, var))) if cyc(p) == c]
    return fs


def state(fh, fv, table):
    with contextlib.redirect_stdout(io.StringIO()) as so:
        h, deck, tab, rf, _, tu, du, ku, gm1 = L.load(argparse.Namespace(dump=fh, vett=VD, grid=None, table=table))
    print(so.getvalue().strip())
    rv = deck.get('rad_vet') or deck['rad_m1']
    c = float(rv.get('c_light', 'nan'))
    z = vett.read_bin(fv)
    rho = h['dens'].astype(float)
    T = gm1*h['eint']/rho*tu
    tau = rho*ku*L.kappa(tab, T, rho*du)*np.diff(rf)[None, None, :]
    E = z['vet_e'].astype(float)
    F = np.array([z['vet_f%d' % q] for q in (1, 2, 3)], float)
    fce = np.sqrt((F**2).sum(0))/(c*E)
    return dict(E=E, F1=F[0], F2=F[1], F3=F[2], fce=fce, tau=tau, T=T, rho=rho, vr=h['velx'].astype(float)), c, rf, \
        dict(face_surface=rv.get('face_surface'), c_light=c, tu=tu, du=du, ku=ku, gamma=gm1 + 1)


def nbr(E):   # max |ln ratio| per cell over face neighbours; periodic in k, j; no wrap in i
    l = np.log(E)
    dk = np.maximum(np.abs(l - np.roll(l, 1, 0)), np.abs(l - np.roll(l, -1, 0)))
    dj = np.maximum(np.abs(l - np.roll(l, 1, 1)), np.abs(l - np.roll(l, -1, 1)))
    di = np.zeros_like(l)
    di[..., 1:] = np.abs(np.diff(l, axis=2))
    di[..., :-1] = np.maximum(di[..., :-1], np.abs(np.diff(l, axis=2)))
    return di, np.maximum(dj, dk)


# ---------------- BSGF
log = []
fe = {}
for p in glob.glob(RUNS + 'BSGF/bin/bsg3d.vet_e.*.bin'):
    c = cyc(p)
    if 10001 <= c <= 10064 and c not in fe:
        fe[c] = p
miss = [c for c in range(10001, 10065) if c not in fe]
if miss:
    sys.exit('missing vet_e cycles %s' % miss)
E1 = vett.read_bin(fe[10001])['vet_e'].astype(float)
nk, nj, ni = E1.shape
di, dl = nbr(E1)
di, dl = di[..., :160], dl[..., :160]
m = (di > LN9) | (dl > LN9)
cells = np.argwhere(m)
print('edge cells', len(cells), cells[:5].tolist())
rad = di[m] > LN9
lat = dl[m] > LN9
mx = np.exp(np.maximum(di[m], dl[m]))
K, J, I = cells.T
off = [(0, 0, 0), (0, 0, -1), (0, 0, 1), (0, -1, 0), (0, 1, 0), (-1, 0, 0), (1, 0, 0)]
NK = np.array([(K + a) % nk for a, b, d in off]).T
NJ = np.array([(J + b) % nj for a, b, d in off]).T
NI = np.array([np.clip(I + d, 0, ni - 1) for a, b, d in off]).T
Es, med = [], []
for c in range(10001, 10065):
    e = E1 if c == 10001 else vett.read_bin(fe[c])['vet_e'].astype(float)
    Es.append(e[NK, NJ, NI])
    med.append(np.median(e[:, :, 140:151].reshape(-1, 11), 0))
Es = np.array(Es)
o = dict(cells=cells, radial_jump=rad, lateral_jump=lat, max_nbr_ratio_c10001=mx,
         E_window=Es.astype(np.float32), cycles=np.arange(10001, 10065),
         shell_median_E_140_150=np.array(med, np.float32), nbr_order=np.array(['self', '-i', '+i', '-j', '+j', '-k', '+k']))
dumps = {}
for c in (10000, 10064):
    fh, fv = find('BSGF', 'bsg3d', 'hydro_w', c), find('BSGF', 'bsg3d', 'vet', c)
    print('BSGF cycle', c, 'hydro_w', fh, 'vet', fv)
    if fh and fv:
        S, cl, rf, info = state(fh[0], fv[0], None)
        dumps[c] = (fh[0], fv[0], info)
        for q, v in S.items():
            o['s%d_%s' % (c, q)] = v[NK, NJ, NI].astype(np.float32)
        print('BSGF info', info)
        # sanity: inner-shell mean F1 vs deck inner flux
        print('BSGF shell-0 mean F1 %.4e, shells 140-150 median fce %s' % (
            S['F1'][..., 0].mean(), np.round(np.median(S['fce'][..., 140:151].reshape(-1, 11), 0), 4)))
        o['r_faces'] = rf
        S1 = S
np.savez_compressed(OUT + 'edges_BSGF_10000.npz', **{k: (v.astype(np.float32) if v.dtype == np.float64 else v)
                                                    for k, v in o.items()})
c0 = max(dumps)
with open(OUT + 'edges_BSGF_10000.txt', 'w') as f:
    f.write('# BSGF edge cells: |ln E - ln E_nbr| > ln 9 at cycle 10001, shells < 160. State columns from the cycle-%d dump '
            '(NO cycle-10000 hydro_w/vet dump exists). E range over cycles 10001-10064. cgs units.\n' % c0)
    f.write('# k j i dir max_ratio E_10001 E_%d |F|/cE tau_cell T_K rho_gcc v_r_cms Emin_win Emax_win\n' % c0)
    for n, (k, j, i) in enumerate(cells):
        d = ('r' if rad[n] else '') + ('l' if lat[n] else '')
        f.write('%3d %3d %3d %-2s %9.3g %10.4e %10.4e %9.3e %9.3e %9.4e %9.3e %10.3e %10.4e %10.4e\n' % (
            k, j, i, d, mx[n], Es[0, n, 0], o['s%d_E' % c0][n, 0], o['s%d_fce' % c0][n, 0], o['s%d_tau' % c0][n, 0],
            o['s%d_T' % c0][n, 0], o['s%d_rho' % c0][n, 0], o['s%d_vr' % c0][n, 0], Es[:, n, 0].min(), Es[:, n, 0].max()))
print('radial', rad.sum(), 'lateral', lat.sum(), 'both', (rad & lat).sum())
for q in ('fce', 'tau', 'T', 'rho', 'vr'):
    v = o['s%d_%s' % (c0, q)][:, 0]
    print('BSGF edge %s: min %.3e med %.3e max %.3e' % (q, v.min(), np.median(v), v.max()))
# the same shells 140-150 statistics for BSGF too (for contrast)
def shellstats(S, name):
    di, dl = nbr(S['E'])
    rat = np.exp(np.maximum(di, dl))
    res, lines = {}, []
    for q in ('E', 'fce', 'tau', 'T', 'rho', 'vr'):
        x = S[q][..., 140:151].reshape(-1, 11)
        res[q] = np.array([np.median(x, 0), np.percentile(x, 5, 0), np.percentile(x, 95, 0)], np.float32)
    res['max_nbr_E_ratio'] = rat[..., 140:151].reshape(-1, 11).max(0).astype(np.float32)
    lines.append('# %s shells 140-150: median [p5 p95] per quantity; max face-neighbour E ratio' % name)
    lines.append('# shell  E  |F|/cE  tau_cell  T_K  rho  v_r_cms  maxEratio')
    for s in range(11):
        lines.append('%3d ' % (140 + s) + ' '.join('%.3e[%.2e %.2e]' % tuple(res[q][:, s]) for q in
                                                    ('E', 'fce', 'tau', 'T', 'rho', 'vr')) + ' %.3g' % res['max_nbr_E_ratio'][s])
    return res, lines


resB, linB = shellstats(S1, 'BSGF cycle %d' % c0)
# ---------------- T9NF
t9 = {}
for c in (2000, 2064):
    fh, fv = find('T9NF', 't9l62', 'hydro_w', c), find('T9NF', 't9l62', 'vet', c)
    print('T9NF cycle', c, 'hydro_w', fh, 'vet', fv)
    if fh and fv:
        t9[c] = (fh[0], fv[0])
ct = min(t9)
S9, c9, rf9, info9 = state(*t9[ct], '/resnick/groups/carnegie_poc/jingze/fresh_prod_1120/tables/rosseland_mesakap_gs98_x0.70_z0.02.txt')
print('T9NF info', info9, 'nshell', S9['E'].shape)
res9, lin9 = shellstats(S9, 'T9NF cycle %d' % ct)
np.savez_compressed(OUT + 'contrast_T9NF_2000.npz', shells=np.arange(140, 151), cycle=ct,
                    **{'T9NF_' + k: v for k, v in res9.items()}, **{'BSGF%d_' % c0 + k: v for k, v in resB.items()})
open(OUT + 'contrast_T9NF_2000.txt', 'w').write('\n'.join(lin9 + [''] + linB) + '\n')
print('\n'.join(lin9 + linB))
print('FILES', dumps, t9, 'vet_e', fe[10001], fe[10064])
