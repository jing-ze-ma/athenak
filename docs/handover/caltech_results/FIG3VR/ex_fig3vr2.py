"""ex_fig3vr2.py OUTDIR: second extraction for vr_compare (USER 12-02). Read only; same reader/kappa/T/grid as ex_fig3vr.py (hrd3d_1129 w3dh).
m35mms and m35zams dump 480: theta-phi maps at the radii where the angle-averaged column optical depth <tau> = 1 and 10 (Schultz+23 Fig. 1 definition:
  tau integrated along radial lines of constant (theta, phi) from the outer boundary, then sin(theta)-weighted angle average).
bsg dump 80 (t 40 d): shell-mean kappa_R(r) -> r_Fe = radius of the maximum of <kappa_R> among shells with 1e5 K < <T> < 4e5 K (Fe peak,
  not the He peak); maps at r_Fe, r_Fe*36/35 (Ma+26: map at 36 Rsun 'just above the iron opacity peak' at ~35 Rsun), r_Fe + 1 Rsun, and 36 Rsun.
Maps (nph, nth) float32: v_r, rho, T linear in r between the bracketing cell centres; rho_nc = rho of the nearest cell centre.
Also saved per star: rc, rf, thf, phf, <tau>(faces), <kappa_R>, <T>, <rho> per shell, r_tau1, r_tau10, r_Fe, kappa_Fe."""
import os, sys, re, numpy as np
sys.path.insert(0, '/resnick/groups/carnegie_poc/jingze/hrd3d_1129'); import w3dh
w3d, r3 = w3dh.w3d, w3dh.r3
RS = 6.957e10; OUT = sys.argv[1]; os.makedirs(OUT, exist_ok=True)
JOBS = [('m35mms', 480), ('m35zams', 480), ('bsg', 80)]   # m35zams 480 = last dump (10 d); Schultz+23 Fig. 1 T42L5.0
for s, n in JOBS:
    c = w3d.RUNS[s]; tab = r3.read_ross(c['table']); fh = c['hydro'] % n; a = w3d.bc.read_binary(fh); t = float(a['time'])
    A, rf, thf, phf = w3d.assemble(a, ['dens', 'eint', 'velx']); del a
    gr = np.array([x.split()[:4] for x in open(c['grid']) if not x.startswith('#') and len(x.split()) == 4], float); nr = A['dens'].shape[2]; rff = gr[3:3+nr+1, 1]
    if len(rff) == nr + 1: rf = rff
    rho = A['dens']; T = (c['gamma']-1)*c['mu']*r3.MU_K*A['eint']/rho; nph, nth, _ = rho.shape
    dr = np.diff(rf); rc = r3.centroid(rf[:-1], rf[1:]); kap = r3.kappa(tab, rho, T); kr = kap*rho
    tauf = np.zeros((nph, nth, nr+1)); tauf[..., :nr] = np.flip(np.cumsum(np.flip(kr*dr, 2), 2), 2)
    w = np.sin(0.5*(thf[1:]+thf[:-1])); sm = lambda Q: (Q*w[None, :, None]).sum((0, 1))/(w.sum()*nph)
    taum = (tauf*w[None, :, None]).sum((0, 1))/(w.sum()*nph); km, Tm, rm = sm(kap), sm(T), sm(rho)
    def rtm(tt):   # radius where <tau>(faces) = tt, log tau linear in r
        j = np.where(taum[:-1] >= tt)[0][-1]
        return rf[j] + np.log(taum[j]/tt)/np.log(taum[j]/max(taum[j+1], 1e-300))*(rf[j+1]-rf[j]) if taum[j+1] > 0 else rf[j+1]
    r1, r10 = rtm(1.0), rtm(10.0); sel = np.where((Tm > 1e5) & (Tm < 4e5))[0]; sel = sel if len(sel) else np.arange(nr); iFe = sel[np.argmax(km[sel])]; rFe = rc[iFe]
    radii = {'tau1': r1, 'tau10': r10} if s in ('m35mms', 'm35zams') else {'rFe': rFe, 'rFe_x36_35': rFe*36/35., 'rFe_p1': rFe + RS, 'r36': 36*RS}
    d = dict(star=s, dump=n, t=t, hydro=os.path.basename(fh), rf=rf, rc=rc, thf=thf, phf=phf, tau_mean=taum, kappa_mean=km, T_mean=Tm, rho_mean=rm,
             r_tau1=r1, r_tau10=r10, r_Fe=rFe, kappa_Fe=km[iFe], T_Fe=Tm[iFe], table=str(c['table']), radii=np.array(list(radii)))
    for nm, rr in radii.items():
        ic = int(np.clip(np.searchsorted(rc, rr)-1, 0, nr-2)); wr = (rr - rc[ic])/(rc[ic+1]-rc[ic]); inn = ic if wr < 0.5 else ic+1
        for q, Q in (('vr', A['velx']), ('rho', rho), ('T', T)): d['map_%s_%s' % (q, nm)] = ((1-wr)*Q[..., ic] + wr*Q[..., ic+1]).astype(np.float32)
        d['map_rhonc_%s' % nm] = rho[..., inn].astype(np.float32); d['r_%s' % nm] = rr; d['rcell_%s' % nm] = rc[inn]
    f = OUT + '/%s_fig3vr2_%05d.npz' % (s, n); np.savez_compressed(f, **d)
    print('WROTE', f, os.path.getsize(f), 't %.6e  r<tau>=1 %.4f  r<tau>=10 %.4f  r_Fe %.4f Rsun (kappa %.3f, <T> %.3e K)  radii %s' % (
          t, r1/RS, r10/RS, rFe/RS, km[iFe], Tm[iFe], {k: round(v/RS, 4) for k, v in radii.items()}), flush=True)
