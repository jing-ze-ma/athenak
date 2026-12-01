"""ex_fig3vr.py OUTDIR: slices for the paper figure vr_compare (Athena++ vs AthenaK, S22 Fig. 3 and Ma+26 Figs. 3/4). Read only.
Per star (dump fixed below), one npz <star>_fig3vr_<dump>.npz (float32 maps, ~5 MB):
  r-theta slices at phi index k = 0 (Ma+26 'phi = 0 plane') and k = nph//2: rho, v_r, v_theta, v_phi, eint, T_gas, E_rad (vet_e), shape (nth, nr)
  theta-phi maps at r = RMAP (cell-centre values, linear in r between the bracketing cell centres): v_r, rho, T_gas, shape (nph, nth)
  per column (nph, nth): r at tau_R = 1 and 2/3 (tau integrated inward from the outer face, w3dn/w3dh method)
  tau_mean(r faces) = sin(theta)-weighted angular mean of the column tau_R; r_photo_3D = radius where tau_mean = 1 (Ma+26 App. definition)
  grids: rf (x1grid faces), thf, phf; t, cycle, hydro and vet file names.
Uses w3d/w3dh/render3d (hrd3d_1129) for the reader, kappa table, gas T and grid; same constants as the hrd3d renders."""
import os, sys, re, numpy as np
sys.path.insert(0, '/resnick/groups/carnegie_poc/jingze/hrd3d_1129'); import w3dh
w3d, r3 = w3dh.w3d, w3dh.r3
RS = 6.957e10; OUT = sys.argv[1]; os.makedirs(OUT, exist_ok=True)
# m35mms: last dump (S22 Fig. 3: time not stated); bsg: dump 80 = t 40.0 d (Ma+26 Figs. 3 and 4: t = 40 d)
JOBS = [('m35mms', 480, 12.0), ('bsg', 80, 36.0)]   # (star, hydro_w dump, RMAP [Rsun]; Ma+26 Fig. 4: r = 36 Rsun; m35mms map at 12 Rsun, near the Fe peak, extra)
only = sys.argv[2:]
for s, n, rmap in JOBS:
    if only and s not in only: continue
    c = w3d.RUNS[s]; tab = r3.read_ross(c['table']); fh = c['hydro'] % n; a = w3d.bc.read_binary(fh); t = float(a['time'])
    cyc = int(re.search(r'cycle=(\d+)', open(fh, 'rb').read(400).decode('latin1'))[1])
    A, rf, thf, phf = w3d.assemble(a, ['dens', 'eint', 'velx', 'vely', 'velz']); del a
    gr = np.array([x.split()[:4] for x in open(c['grid']) if not x.startswith('#') and len(x.split()) == 4], float); nr = A['dens'].shape[2]; rff = gr[3:3+nr+1, 1]
    if len(rff) == nr + 1: rf = rff
    rho = A['dens']; T = (c['gamma']-1)*c['mu']*r3.MU_K*A['eint']/rho; nph, nth, _ = rho.shape
    fv = c['hydro'].replace('hydro_w', 'vet') % n
    if not os.path.exists(fv): raise SystemExit('missing ' + fv)
    hv = w3d.bc.read_binary(fv); tv = float(hv['time'])
    if 'vet_e' not in hv['mb_data']: raise SystemExit('no vet_e in %s: %s' % (fv, list(hv['mb_data'])))
    Er = w3d.assemble(hv, ['vet_e'])[0]['vet_e']; del hv
    dr = np.diff(rf); rc = r3.centroid(rf[:-1], rf[1:]); kr = r3.kappa(tab, rho, T)*rho
    tauf = np.zeros((nph, nth, nr+1)); tauf[..., :nr] = np.flip(np.cumsum(np.flip(kr*dr, 2), 2), 2)
    def rtau(tt):   # per column: exact crossing inside the outermost cell whose inner-face tau >= tt (w3dn.pvel)
        ge = tauf[..., :nr] >= tt; i = nr-1-np.argmax(ge[..., ::-1], -1); ta = np.take_along_axis(tauf, (i+1)[..., None], -1)[..., 0]; k = np.take_along_axis(kr, i[..., None], -1)[..., 0]
        return np.where(ge[..., 0], rf[i+1]-(tt-ta)/np.maximum(k, 1e-300), rf[0])
    w = np.sin(0.5*(thf[1:]+thf[:-1])); taum = (tauf*w[None, :, None]).sum((0, 1))/(w.sum()*nph)   # faces
    j = np.where(taum[:-1] >= 1)[0][-1]; rph3 = rf[j] + (np.log(taum[j]) - 0.0)/(np.log(taum[j]) - np.log(max(taum[j+1], 1e-300)))*(rf[j+1]-rf[j]) if taum[j+1] > 0 else rf[j+1]
    ic = np.clip(np.searchsorted(rc, rmap*RS)-1, 0, nr-2); wr = (rmap*RS - rc[ic])/(rc[ic+1]-rc[ic])
    mp = lambda Q: ((1-wr)*Q[..., ic] + wr*Q[..., ic+1]).astype(np.float32)
    d = dict(star=s, dump=n, t=t, cycle=cyc, t_vet=tv, hydro=os.path.basename(fh), vet=os.path.basename(fv), rf=rf, rc=rc, thf=thf, phf=phf,
             gamma=c['gamma'], mu=c['mu'], table=c['table'], k_slices=np.array([0, nph//2]), rmap_rsun=rmap,
             r_tau1=rtau(1.0).astype(np.float32), r_tau23=rtau(2/3.).astype(np.float32), tau_mean=taum, r_photo_3D=rph3,
             map_vr=mp(A['velx']), map_rho=mp(rho), map_T=mp(T))
    for k, tag in ((0, 'k0'), (nph//2, 'kmid')):
        for nm, Q in (('rho', rho), ('vr', A['velx']), ('vth', A['vely']), ('vph', A['velz']), ('eint', A['eint']), ('T', T), ('Erad', Er)):
            d['%s_%s' % (nm, tag)] = Q[k].astype(np.float32)
    f = OUT + '/%s_fig3vr_%05d.npz' % (s, n); np.savez_compressed(f, **d)
    print('WROTE', f, os.path.getsize(f), 't %.6e cycle %d t_vet %.6e r_photo_3D %.4f Rsun  map r %.2f Rsun' % (t, cyc, tv, rph3/RS, rmap), flush=True)
