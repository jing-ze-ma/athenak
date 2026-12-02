"""movframes.py STAR NPROC: HRDMOV (orion 02g) driver.
Pass 1: renders every chosen dump with w3dmov.py (= hrd3d_1129/w3dn1.py, run_tau1.sh settings CAM=sym EL=35 CAPMAP=Blues_r, 2400 px window, BAR=1 for px/R_sun only)
with FIXLIM (fixed per-star T_ph [lo, hi] and 3 sigma_vr) and MOVRAW (uncropped 2400 px RGBA + stats), NPROC worker processes.
Pass 2: one crop window per star = union of the alpha bboxes of all its frames; one resize factor k = 1000 / long side; frames.csv, scale line;
self-check: last frame cropped to its own bbox and resized to 1600 like hrd3d_1129/out_tau1/hrd3d_<star>_<dump>.png, compared pixel by pixel."""
import os, sys, json, multiprocessing as mp
os.environ.update(FIXLIM='1', MOVRAW='1', BAR='1', CAM='sym', EL='35', CAPMAP='Blues_r')
M = '/resnick/groups/carnegie_poc/jingze/hrdmov_1202'; H = '/resnick/groups/carnegie_poc/jingze/hrd3d_1129'
S, NP = sys.argv[1], int(sys.argv[2]); LONG = int(os.environ.get('LONG', '1000'))
LAST = dict(bsg=114, m35mms=480, m35zams=480, t9mlt=249)[S]
DUMPS = dict(bsg=list(range(0, 115)), m35mms=list(range(0, 481, 4)), m35zams=list(range(0, 481, 4)), t9mlt=list(range(0, 250, 2)) + [249])[S]
def work(n):
    sys.path.insert(0, M); import w3dmov
    raw = '%s/raw/%s/%s_%05d.png' % (M, S, S, n); js = raw[:-4] + '.json'
    if os.path.exists(js): return json.load(open(js))
    c = w3dmov.w3d.RUNS[S]
    if not os.path.exists(c['hydro'] % n): return dict(dump=n, missing=True)
    r = w3dmov.render(S, n, raw); r['dump'] = n; json.dump(r, open(js, 'w')); print('FRAME', S, n, flush=True); return r
if __name__ == '__main__':
    os.makedirs('%s/raw/%s' % (M, S), exist_ok=True); os.makedirs('%s/frames/%s' % (M, S), exist_ok=True)
    with mp.get_context('spawn').Pool(NP, maxtasksperchild=4) as P: R = P.map(work, DUMPS, chunksize=1)
    miss = [r['dump'] for r in R if r.get('missing')]; R = [r for r in R if not r.get('missing')]
    import numpy as np
    from PIL import Image
    x0 = min(r['bbox'][0] for r in R); y0 = min(r['bbox'][1] for r in R); x1 = max(r['bbox'][2] for r in R); y1 = max(r['bbox'][3] for r in R)
    w, h = x1 - x0, y1 - y0; k = LONG / max(w, h); W, Hh = round(w*k), round(h*k)
    with open('%s/frames/%s/frames.csv' % (M, S), 'w') as F:
        F.write('dump,t_d,v_rms_kms,dTrms,dIrms,T_clip_frac,vr_clip_frac\n')
        for r in R:
            im = Image.open('%s/raw/%s/%s_%05d.png' % (M, S, S, r['dump'])).crop((x0, y0, x1, y1)).resize((W, Hh), Image.LANCZOS)
            im.save('%s/frames/%s/hrdmov_%s_%05d.png' % (M, S, S, r['dump']), optimize=True)
            F.write('%d,%.5f,%.4f,%.6f,%.6f,%.5f,%.5f\n' % (r['dump'], r['t']/86400, r['vrms'], r['dTrms'], r['dIrms'], r['T_clip'], r['vr_clip']))
    pl = [r['ppr'] for r in R if r['dump'] == LAST and r.get('ppr')]
    ppr = pl[0] if pl else float('nan')
    scale = '%s: frames %d (dumps %d..%d), frame size %dx%d px, crop window (x0, y0, x1, y1) = (%d, %d, %d, %d) in the 2400 px window, k = %.6f, px_per_Rsun %.4f (window %.4f, at the last dump\'s median r_ph on the central axis), fixed T_ph %.0f-%.0f K, 3 sigma_vr %.2f km/s; missing dumps: %s' % (
        S, len(R), R[0]['dump'], R[-1]['dump'], W, Hh, x0, y0, x1, y1, k, ppr*k, ppr, R[-1]['lo'], R[-1]['hi'], R[-1]['s3'], miss or 'none')
    open('%s/frames/%s/scale_mov.txt' % (M, S), 'w').write(scale + '\n'); print('SCALE', scale, flush=True)
    rl = [r for r in R if r['dump'] == LAST][0]; a = Image.open('%s/raw/%s/%s_%05d.png' % (M, S, S, LAST)); bx = rl['bbox']
    a = a.crop(bx); kk = 1600/max(a.size); a = np.asarray(a.resize((round(a.size[0]*kk), round(a.size[1]*kk)), Image.LANCZOS)); b = np.asarray(Image.open('%s/out_tau1/hrd3d_%s_%05d.png' % (H, S, LAST)))
    if a.shape != b.shape: chk = 'SELFCHK %s last dump %d: size %s vs hrd3d %s (crop differs)' % (S, LAST, a.shape, b.shape)
    else:
        d = np.abs(a[..., :3].astype(int) - b[..., :3].astype(int)).max(-1); m = (a[..., 3] > 0) & (b[..., 3] > 0)
        chk = 'SELFCHK %s last dump %d vs hrd3d_1129/out_tau1/hrd3d_%s_%05d.png (own-bbox crop, 1600 px): alpha identical %s, RGB max diff %d over drawn pixels, fraction of drawn pixels with any RGB diff %.5f' % (S, LAST, S, LAST, bool((a[..., 3] == b[..., 3]).all()), int(d[m].max()) if m.any() else -1, float((d[m] > 0).mean()) if m.any() else -1)
    open('%s/frames/%s/selfcheck.txt' % (M, S), 'w').write(chk + '\n'); print(chk, flush=True)
