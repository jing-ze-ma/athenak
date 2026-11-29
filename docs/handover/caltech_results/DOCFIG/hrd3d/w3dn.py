"""w3dn.py STAR DUMP OUT.png: USER 11-29 HR insets, final spec. Photosphere = gas T at tau_R = 2/3 (w3dh.tph), matplotlib Blues, limits = 1st-99th percentile of T_ph over the shown cap;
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
def render(s, n, out):
    import pyvista as pv
    c = w3d.RUNS[s]; D = w3d.reduce(s, n); t = float(D['t']); D = w3d.trim(D, c['rin']); D['Tph'] = w3dh.tph(s, n)
    cfg = dict(cap='T', cap_points=True, teff_smooth=0, rph_smooth=2); nph, nth = D['rph'].shape; km, jm = nph//2, nth//2
    fs = [r3.face_phi(pv, D, 0, 0, nth, 0), r3.face_phi(pv, D, nph-1, jm, nth, 1), r3.face_th(pv, D, nth-1, 0, nph, 1), r3.face_th(pv, D, 0, 0, km, 0), r3.face_phi(pv, D, km-1, 0, jm, 1), r3.face_th(pv, D, jm, km, nph, 0)]
    fs = [f for f in fs if f.n_cells]; vmax = max(float(np.abs(np.asarray(f['f'])).max()) for f in fs)
    V, A = [], []                                                       # USER: faces / (3 sigma_vr), sigma = area-weighted rms over all shown faces, mean removed
    for f in fs:
        v = np.asarray(f['f'], float)
        if len(v) == f.n_cells: a = np.asarray(f.compute_cell_sizes(length=False, area=True, volume=False)['Area'], float)
        else: a = np.ones_like(v)
        V.append(v); A.append(a)
    V, A = np.concatenate(V), np.concatenate(A); mu = (V*A).sum()/A.sum(); sig = float(np.sqrt(((V - mu)**2*A).sum()/A.sum())); s3 = 3*sig; clip = float((A*(np.abs(V/s3) > 1)).sum()/A.sum())
    caps = [(0, nph, jm, nth), (0, km, 0, jm)]; shown = np.ones((nph, nth), bool); shown[km:, :jm] = False
    lo, hi = np.percentile(D['Tph'][shown], [1, 99])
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
    img = pl.screenshot(None, transparent_background=True, return_img=True); pl.close()
    from PIL import Image
    a = img[..., 3] > 0; ys, xs = np.where(a); im = Image.fromarray(img).crop((xs.min(), ys.min(), xs.max()+1, ys.max()+1)); w, h = im.size; k = 1600/max(w, h); im = im.resize((round(w*k), round(h*k)), Image.LANCZOS); im.save(out)
    return t, lo, hi, vmax, s3, clip, im.size
if __name__ == '__main__':
    s, n, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]; t, lo, hi, vmax, s3, clip, sz = render(s, n, out)
    print('RANGE %s %d %.3f %.0f %.0f %.2f %.2f %.4f %dx%d' % (s, n, t/86400, lo, hi, vmax, s3, clip, sz[0], sz[1]), flush=True)
