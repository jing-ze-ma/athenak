"""w3dmov.py = copy of hrd3d_1129/w3dn1.py for the HRDMOV movie frames (orion 02g): FIXLIM fixed per-star T_ph/3 sigma_vr, MOVRAW saves the uncropped 2400 px window + stats, caches in hrdmov_1202/cache. Original doc:
w3dn1.py STAR DUMP OUT.png (NOTE 30h, USER: tau_R = 1): w3dn.py with only the photospheric depth changed 2/3 -> 1 (LEV) for the cap colour T_ph, the photospheric velocities and the scale-bar reference radius; cap geometry (w3d.reduce r_ph), faces, camera unchanged.
Original: w3dn.py USER 11-29 HR insets, final spec. Photosphere = gas T at tau_R = 2/3 (w3dh.tph), matplotlib Blues, limits = 1st-99th percentile of T_ph over the shown cap;
quarter notch as in the mov3d posters (w3d.render variant notch); faces = v_r / max|v_r| over all shown faces (notch + side), cmasher fusion -1..1; inner notch face grey.
Camera: the mov3d camera (az 30, el 30, z up) with the elevation lowered 10 deg (more of the v_r faces), all four stars.
Transparent RGBA, no text, cropped, long side 1600 px. Read only."""
import os, sys
os.environ['VTK_DEFAULT_OPENGL_WINDOW'] = 'vtkEGLRenderWindow'
sys.path.insert(0, '/resnick/groups/carnegie_poc/jingze/hrd3d_1129'); import w3dh
w3d, r3, np, RS = w3dh.w3d, w3dh.r3, w3dh.np, w3dh.RS
import matplotlib; BLUES = matplotlib.colormaps[os.environ.get('CAPMAP', 'Blues')]
from matplotlib.colors import ListedColormap
FUSR = ListedColormap(np.load(w3d.D0 + '/lut_fusion.npy')[::-1])   # USER: reversed fusion, v_r > 0 (outward) orange, v_r < 0 blue
TCLIP = [None]; FIX = dict(bsg=(12435., 18042., 25.95), m35mms=(22617., 45422., 81.21), m35zams=(43683., 44527., 7.63), t9mlt=(15857., 27108., 104.45))   # HRDMOV 02g (orion NOTE: ranges.txt last dump)
BARIN = [False]; INFO = [None]; PV = [None]; CONTR = [None]; CROPI = [None]
LEV = float(os.environ.get('LEV', '1.0')); LT = '' if LEV == 1.0 else '_lev%.4f' % LEV; RPH1 = [None]   # LEV env only for the 2/3 self-check
def tph1(s, n):                                                     # NOTE 30h: gas T and r_ph at each column's tau_R = LEV = 1 (w3d.reduce's tau and r_ph), log T linear in r between the bracketing cell centres
    f = '/resnick/groups/carnegie_poc/jingze/hrdmov_1202/cache/tph1_%s_%05d%s.npz' % (s, n, LT)
    if os.path.exists(f): z = np.load(f); return z['T'], z['rph']
    c = w3d.RUNS[s]; tab = r3.read_ross(c['table']); a = w3d.bc.read_binary(c['hydro'] % n); A, rf, thf, phf = w3d.assemble(a, ['dens', 'eint']); del a
    gr = np.array([x.split()[:4] for x in open(c['grid']) if not x.startswith('#') and len(x.split()) == 4], float); nr = A['dens'].shape[2]; rff = gr[3:3+nr+1, 1]
    if len(rff) == nr + 1: rf = rff
    rho = A['dens']; T = (c['gamma']-1)*c['mu']*r3.MU_K*A['eint']/rho; del A
    dr = np.diff(rf); rc = r3.centroid(rf[:-1], rf[1:]); kr = r3.kappa(tab, rho, T)*rho; nph, nth, _ = rho.shape; tauf = np.zeros((nph, nth, nr+1)); tauf[..., :nr] = np.flip(np.cumsum(np.flip(kr*dr, 2), 2), 2)
    ge = tauf[..., :nr] >= LEV; i = nr-1-np.argmax(ge[..., ::-1], -1); ta = np.take_along_axis(tauf, (i+1)[..., None], -1)[..., 0]; k = np.take_along_axis(kr, i[..., None], -1)[..., 0]
    rph = np.where(ge[..., 0], rf[i+1]-(LEV-ta)/np.maximum(k, 1e-300), rf[0]); ic = np.clip(np.searchsorted(rc, rph)-1, 0, nr-2); w = np.clip((rph-rc[ic])/(rc[ic+1]-rc[ic]), 0, 1)
    lT = np.log(T); out = np.exp((1-w)*np.take_along_axis(lT, ic[..., None], -1)[..., 0] + w*np.take_along_axis(lT, (ic+1)[..., None], -1)[..., 0]); np.savez(f, T=out, rph=rph); return out, rph
def pvel(s, n):                                                    # USER: v_r, v_theta, v_phi at each column's tau_R = 2/3 (w3dh.tph's r_ph), linear in r between the bracketing cell centres
    f = '/resnick/groups/carnegie_poc/jingze/hrdmov_1202/cache/pvel1_%s_%05d%s.npz' % (s, n, LT)
    if os.path.exists(f): z = np.load(f); return z['vr'], z['vt'], z['vp']
    c = w3d.RUNS[s]; tab = r3.read_ross(c['table']); a = w3d.bc.read_binary(c['hydro'] % n); A, rf, thf, phf = w3d.assemble(a, ['dens', 'eint', 'velx', 'vely', 'velz']); del a
    gr = np.array([x.split()[:4] for x in open(c['grid']) if not x.startswith('#') and len(x.split()) == 4], float); nr = A['dens'].shape[2]; rff = gr[3:3+nr+1, 1]
    if len(rff) == nr + 1: rf = rff
    rho = A['dens']; T = (c['gamma']-1)*c['mu']*r3.MU_K*A['eint']/rho
    dr = np.diff(rf); rc = r3.centroid(rf[:-1], rf[1:]); kr = r3.kappa(tab, rho, T)*rho; nph, nth, _ = rho.shape; tauf = np.zeros((nph, nth, nr+1)); tauf[..., :nr] = np.flip(np.cumsum(np.flip(kr*dr, 2), 2), 2)
    ge = tauf[..., :nr] >= LEV; i = nr-1-np.argmax(ge[..., ::-1], -1); ta = np.take_along_axis(tauf, (i+1)[..., None], -1)[..., 0]; k = np.take_along_axis(kr, i[..., None], -1)[..., 0]
    rph = np.where(ge[..., 0], rf[i+1]-(LEV-ta)/np.maximum(k, 1e-300), rf[0]); ic = np.clip(np.searchsorted(rc, rph)-1, 0, nr-2); w = np.clip((rph-rc[ic])/(rc[ic+1]-rc[ic]), 0, 1)
    at = lambda Q: (1-w)*np.take_along_axis(Q, ic[..., None], -1)[..., 0] + w*np.take_along_axis(Q, (ic+1)[..., None], -1)[..., 0]
    vr, vt, vp = at(A['velx']), at(A['vely']), at(A['velz']); np.savez(f, vr=vr, vt=vt, vp=vp); return vr, vt, vp
def render(s, n, out):
    import pyvista as pv
    c = w3d.RUNS[s]; D = w3d.reduce(s, n); t = float(D['t']); D = w3d.trim(D, c['rin']); D['Tph'], RPH1[0] = tph1(s, n)
    cfg = dict(cap='T', cap_points=True, teff_smooth=0, rph_smooth=2); nph, nth = D['rph'].shape; km, jm = nph//2, nth//2
    fs = [r3.face_phi(pv, D, 0, 0, nth, 0), r3.face_phi(pv, D, nph-1, jm, nth, 1), r3.face_th(pv, D, nth-1, 0, nph, 1), r3.face_th(pv, D, 0, 0, km, 0), r3.face_phi(pv, D, km-1, 0, jm, 1), r3.face_th(pv, D, jm, km, nph, 0)]
    fs = [f for f in fs if f.n_cells]; vmax = max(float(np.abs(np.asarray(f['f'])).max()) for f in fs)
    V, A = [], []                                                       # USER: faces / (3 sigma_vr), sigma = area-weighted rms over all shown faces, mean removed
    for f in fs:
        v = np.asarray(f['f'], float)
        if len(v) == f.n_cells: a = np.asarray(f.compute_cell_sizes(length=False, area=True, volume=False)['Area'], float)
        else: a = np.ones_like(v)
        V.append(v); A.append(a)
    V, A = np.concatenate(V), np.concatenate(A); mu = (V*A).sum()/A.sum(); sig = float(np.sqrt(((V - mu)**2*A).sum()/A.sum())); s3 = 3*sig
    if os.environ.get('FIXLIM'): s3 = FIX[s][2]   # HRDMOV 02g: fixed 3 sigma_vr per star (km/s, last-dump value)
    clip = float((A*(np.abs(V/s3) > 1)).sum()/A.sum())
    caps = [(0, nph, jm, nth), (0, km, 0, jm)]; shown = np.ones((nph, nth), bool); shown[km:, :jm] = False
    lo, hi = np.percentile(D['Tph'][shown], [1, 99])
    if os.environ.get('FIXLIM'): lo, hi = FIX[s][0], FIX[s][1]   # HRDMOV 02g: fixed T_ph limits per star
    TCLIP[0] = float(((D['Tph'][shown] < lo) | (D['Tph'][shown] > hi)).mean())
    VR, VT, VP = pvel(s, n); thv0 = 0.5*(D['thf'][1:] + D['thf'][:-1]); ws0 = np.broadcast_to(np.sin(thv0)[None, :], VR.shape)[shown]
    sg = lambda q: float(np.sqrt((((q[shown] - (q[shown]*ws0).sum()/ws0.sum())**2)*ws0).sum()/ws0.sum()))/1e5
    sr, st_, sp_ = sg(VR), sg(VT), sg(VP); vrms = float(np.sqrt(sr**2 + st_**2 + sp_**2)); PV[0] = (sr, float(np.hypot(st_, sp_)), vrms)
    thv = 0.5*(D['thf'][1:] + D['thf'][:-1]); wsin = np.broadcast_to(np.sin(thv)[None, :], D['Tph'].shape); tmean = float((D['Tph']*wsin)[shown].sum()/wsin[shown].sum()); dTmax = float(np.abs(D['Tph'][shown]/tmean - 1).max()); wv = wsin[shown]; dTrms = float(np.sqrt((((D['Tph'][shown]/tmean - 1)**2)*wv).sum()/wv.sum())); t4 = D['Tph'][shown]**4; t4m = (t4*wv).sum()/wv.sum(); dIrms = float(np.sqrt((((t4/t4m - 1)**2)*wv).sum()/wv.sum())); CONTR[0] = (dTrms, dIrms)
    S = 2400; pv.OFF_SCREEN = True; pl = pv.Plotter(off_screen=True, window_size=(S, S), lighting='none')
    pl.add_light(pv.Light(light_type='headlight', intensity=0.55)); pl.add_light(pv.Light(position=(1.0, -0.3, 1.2), focal_point=(0, 0, 0), light_type='scene light', intensity=0.55))
    for f in fs:
        f['f'] = np.clip(np.asarray(f['f'])/s3, -1, 1); pl.add_mesh(f, scalars='f', cmap=FUSR, clim=(-1, 1), show_scalar_bar=False, ambient=0.75, diffuse=0.3, specular=0.0)
    for q in caps:
        pl.add_mesh(r3.cap(pv, D, cfg, *q), scalars='c', cmap=BLUES, clim=(lo/1e3, hi/1e3), show_scalar_bar=False, ambient=max(c.get('amb', 0.3), 0.65), diffuse=min(c.get('dif', 0.7), 0.40), specular=0.0)
    pl.add_mesh(r3.inner(pv, D, km, nph, 0, jm), color='#555555', ambient=0.3)
    phc = 0.5*(D['phf'][0]+D['phf'][-1]); d0 = np.array([np.cos(phc), np.sin(phc), 0.]); z = np.array([0., 0., 1.]); side = np.cross(z, d0)
    TH, PH = np.meshgrid(np.linspace(D['thf'][0], D['thf'][-1], 9), np.linspace(D['phf'][0], D['phf'][-1], 9))
    box = np.concatenate([r3.sph(np.full(TH.shape, rr), TH, PH).reshape(-1, 3) for rr in (D['rf'][0]/RS, c['rview'])]); foc = 0.5*(box.min(0)+box.max(0)); ext = np.linalg.norm(box.max(0)-box.min(0))
    az, el = np.radians(float(os.environ.get('AZ', c['az']))), np.radians(float(os.environ.get('EL', c['el'] - 10)))              # USER: the mov3d camera for all four, elevation lowered 10 deg (more of the v_r faces)
    eye = (d0*np.cos(az)+side*np.sin(az))*np.cos(el)+z*np.sin(el); up = z
    if os.environ.get('CAM') == 'sym':                                  # 29v5: central radial axis vertical (inner end down), azimuth along the diagonal toward the notch (phi high, theta low)
        thc, phc2 = 0.5*(D['thf'][0]+D['thf'][-1]), 0.5*(D['phf'][0]+D['phf'][-1])
        dc = np.array([np.sin(thc)*np.cos(phc2), np.sin(thc)*np.sin(phc2), np.cos(thc)]); eth = np.array([np.cos(thc)*np.cos(phc2), np.cos(thc)*np.sin(phc2), -np.sin(thc)]); eph = np.array([-np.sin(phc2), np.cos(phc2), 0.])
        g = (eph - eth)/np.sqrt(2.); elv = np.radians(float(os.environ.get('EL', 25))); eye = g*np.cos(elv) + dc*np.sin(elv); up = dc
    pl.camera.position = tuple(foc+eye*ext*3); pl.camera.focal_point = tuple(foc); pl.camera.up = tuple(up); pl.camera.view_angle = 25
    pl.reset_camera(bounds=(box[:, 0].min(), box[:, 0].max(), box[:, 1].min(), box[:, 1].max(), box[:, 2].min(), box[:, 2].max())); pl.camera.up = tuple(up); pl.camera.zoom(1.1); pl.reset_camera_clipping_range()
    img = pl.screenshot(None, transparent_background=True, return_img=True)
    ppr = None
    if os.environ.get('BAR'):                                         # USER: scale bar at the true scale: pixels per R_sun at the depth of the photosphere point on the central axis
        ren = pl.renderer; cam = pl.camera; fp, pp_ = np.array(cam.focal_point), np.array(cam.position); fw = (fp - pp_)/np.linalg.norm(fp - pp_); upv = np.array(cam.GetViewUp()); rt = np.cross(fw, upv); rt /= np.linalg.norm(rt)
        thc, phc3 = 0.5*(D['thf'][0]+D['thf'][-1]), 0.5*(D['phf'][0]+D['phf'][-1]); dc3 = np.array([np.sin(thc)*np.cos(phc3), np.sin(thc)*np.sin(phc3), np.cos(thc)]); Pref = dc3*float(np.median(RPH1[0]))/RS
        def w2d(q):
            ren.SetWorldPoint(q[0], q[1], q[2], 1.0); ren.WorldToDisplay(); x, y, _ = ren.GetDisplayPoint(); return np.array([x, y])
        ppr = float(np.linalg.norm(w2d(Pref + rt*10.0) - w2d(Pref))/10.0)
    pl.close()
    from PIL import Image
    if os.environ.get('MOVRAW'):   # HRDMOV 02g: save the uncropped 2400 px window; crop/resize done per star in pass 2 (one window for all frames)
        Image.fromarray(img).save(out); aa = img[..., 3] > 0; yy, xx = np.where(aa)
        return dict(t=t, lo=lo, hi=hi, s3=s3, vr_clip=clip, T_clip=TCLIP[0], vrms=PV[0][2], dTrms=CONTR[0][0], dIrms=CONTR[0][1], ppr=ppr, bbox=(int(xx.min()), int(yy.min()), int(xx.max())+1, int(yy.max())+1))
    a = img[..., 3] > 0; ys, xs = np.where(a); im = Image.fromarray(img).crop((xs.min(), ys.min(), xs.max()+1, ys.max()+1)); barL = None
    if ppr and os.environ.get('PPRONLY'):
        CROPI[0] = (int(xs.min()), int(ys.min()), im.size[0], im.size[1])
    if ppr and not os.environ.get('PPRONLY'):
        wpx = im.size[0]; barL = 10.0**np.floor(np.log10(0.35*wpx/ppr)); blen = barL*ppr
        import matplotlib.pyplot as plt
        W0, H0 = im.size; mh = int(0.16*H0); A0 = np.asarray(im)[..., 3] > 0; fsz = 0.30*mh*72/100; col = 'black' if os.environ.get('BARBLACK') else 'white'
        lab = r'$%d\,\mathrm{R_\odot}$' % int(round(barL)) if barL >= 1 else r'$%g\,\mathrm{R_\odot}$' % barL
        lines = []
        if os.environ.get('INFO'):                                    # USER: v_rms (photosphere) and |dT/T|_max, all upright
            vr_ = PV[0][2]; vs = ('%.0f' % float('%.3g' % vr_)) if vr_ >= 100 else ('%.0f' % float('%.2g' % vr_)) if vr_ >= 10 else ('%.2g' % vr_)
            lines = [r'$\mathrm{v_{rms}} = %s\,\mathrm{km\,s^{-1}}$' % vs, r'$\mathrm{\delta T_{rms}/\langle T\rangle} = %s\,\%%$' % ('%.2g' % (100*CONTR[0][0]))]; INFO[0] = (vs, '%.2g' % (100*CONTR[0][0]))
        mf = plt.figure(dpi=100); rr = mf.canvas.get_renderer()
        def ext(tx):
            t_ = mf.text(0, 0, tx, fontsize=fsz); b = t_.get_window_extent(renderer=rr); t_.remove(); return b.width, b.height
        LEFT = bool(os.environ.get('INFOLEFT')) and bool(lines); gap = 0.10*mh; lh = 1.15*max(ext(lines[0])[1], ext(lines[1])[1]) if lines else 0
        def below(x0, x1):                                            # first free row below the wedge's lowest pixel in the columns x0..x1
            cols = A0[:, max(0, int(x0)):min(W0, int(x1) + 1)]; rows = np.where(cols.any(axis=1))[0]; return (rows.max() + 1 if rows.size else 0) + gap
        xr1 = 0.985*W0; xr0 = xr1 - blen; wl_, hl_ = ext(lab); barh = 0.20*mh
        rblock = [] if LEFT else lines                                # t9mlt: the lines stack above the label in the right block
        wr = max([blen, wl_] + [ext(q)[0] for q in rblock]); ytip = float(np.where(A0.any(axis=1))[0].max() + 1)   # USER: block bottoms aligned with the wedge's lowest drawn point
        yr = ytip - (len(rblock)*lh + hl_ + 0.12*mh + barh)
        ylines_r = [yr + k*lh for k in range(len(rblock))]; ylab = yr + len(rblock)*lh; ybar = ylab + hl_ + 0.12*mh + barh/2; bottom = ybar + barh/2 + gap
        if LEFT:
            xL = 0.015*W0; wlft = max(ext(q)[0] for q in lines); yl = ytip - 2*lh; ylines_l = [yl + k*lh for k in range(2)]; bottom = max(bottom, yl + 2*lh + gap)
        Hc = int(max(H0, bottom)); canvas = np.zeros((Hc, W0, 4), np.uint8); canvas[:H0] = np.asarray(im); plt.close(mf)
        BARIN[0] = bottom <= H0
        fig = plt.figure(figsize=(W0/100, Hc/100), dpi=100); ax = fig.add_axes([0, 0, 1, 1]); ax.imshow(canvas, interpolation='none'); ax.set_xlim(0, W0); ax.set_ylim(Hc, 0); ax.axis('off')
        ax.plot([xr0, xr1], [ybar, ybar], color=col, lw=5, solid_capstyle='butt')
        for xx in (xr0, xr1): ax.plot([xx, xx], [ybar - barh/2, ybar + barh/2], color=col, lw=5, solid_capstyle='butt')
        ax.text(0.5*(xr0 + xr1), ylab, lab, color=col, ha='center', va='top', fontsize=fsz)
        for q, yq in zip(rblock, ylines_r): ax.text(xr1, yq, q, color=col, ha='right', va='top', fontsize=fsz)
        if LEFT:
            for q, yq in zip(lines, ylines_l): ax.text(xL, yq, q, color=col, ha='left', va='top', fontsize=fsz)
        fig.canvas.draw(); arr = np.asarray(fig.canvas.buffer_rgba()).copy(); plt.close(fig); im = Image.fromarray(arr)
        a2 = arr[..., 3] > 0; ys, xs = np.where(a2); im = im.crop((xs.min(), ys.min(), xs.max()+1, ys.max()+1))
    w, h = im.size; k = 1600/max(w, h); im = im.resize((round(w*k), round(h*k)), Image.LANCZOS); im.save(out)
    if os.environ.get('PPRONLY'): print('PPR %s crop_window %s k %.6f ppr_window %.4f ppr_final %.4f final %dx%d' % (s, CROPI[0], k, ppr, ppr*k, im.size[0], im.size[1]), flush=True)
    if barL and not os.environ.get('PPRONLY'): print('BAR %s %g R_sun, %.2f px per R_sun in the 2400 px window, %s' % (s, barL, ppr, 'all inside the frame' if BARIN[0] else 'canvas extended below the frame'), flush=True)
    print('DTMAX %s %.4f vlabel %s' % (s, dTmax, INFO[0]), flush=True); print('CONTR %s dTrms %.5f dIrms %.5f' % (s, CONTR[0][0], CONTR[0][1]), flush=True); print('PVEL %s sigma_r %.3f sigma_t %.3f v_rms %.3f zeta_est %.3f' % (s, PV[0][0], PV[0][1], PV[0][2], np.sqrt(2)*PV[0][2]/np.sqrt(3)), flush=True)
    return t, lo, hi, vmax, s3, clip, im.size
if __name__ == '__main__':
    s, n, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]; t, lo, hi, vmax, s3, clip, sz = render(s, n, out)
    print('RANGE %s %d %.3f %.0f %.0f %.2f %.2f %.4f %dx%d' % (s, n, t/86400, lo, hi, vmax, s3, clip, sz[0], sz[1]), flush=True)
