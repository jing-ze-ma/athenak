"""movframes2.py STAR NPROC: HRDMOV in-between frames (orion 02h). Renders the new dumps exactly as movframes.py (w3dmov.py, FIXLIM, MOVRAW, run_tau1 settings),
then crops with the SAME per-star window and resize factor as 02g (window = union of the 02g frames' alpha bboxes, recomputed from their saved json = scale_mov.txt values),
lists new dumps whose alpha bbox spills over that window (they are clipped), and rewrites frames.csv (all frames, dump order) and scale_mov.txt (frame count only changed)."""
import os, sys, json, glob, multiprocessing as mp
os.environ.update(FIXLIM='1', MOVRAW='1', BAR='1', CAM='sym', EL='35', CAPMAP='Blues_r')
M = '/resnick/groups/carnegie_poc/jingze/hrdmov_1202'
S, NP = sys.argv[1], int(sys.argv[2]); LONG = 1000
OLD = dict(bsg=list(range(0, 115)), m35mms=list(range(0, 481, 4)), m35zams=list(range(0, 481, 4)), t9mlt=list(range(0, 250, 2)) + [249])[S]
NEW = dict(bsg=[], m35mms=list(range(2, 481, 4)), m35zams=list(range(2, 481, 4)), t9mlt=list(range(1, 248, 2)))[S]
def work(n):
    sys.path.insert(0, M); import w3dmov
    raw = '%s/raw/%s/%s_%05d.png' % (M, S, S, n); js = raw[:-4] + '.json'
    if os.path.exists(js): return json.load(open(js))
    c = w3dmov.w3d.RUNS[S]
    if not os.path.exists(c['hydro'] % n): return dict(dump=n, missing=True)
    r = w3dmov.render(S, n, raw); r['dump'] = n; json.dump(r, open(js, 'w')); print('FRAME', S, n, flush=True); return r
if __name__ == '__main__':
    with mp.get_context('spawn').Pool(NP, maxtasksperchild=4) as P: RN = P.map(work, NEW, chunksize=1)
    miss = [r['dump'] for r in RN if r.get('missing')]; RN = [r for r in RN if not r.get('missing')]
    RO = [json.load(open('%s/raw/%s/%s_%05d.json' % (M, S, S, n))) for n in OLD]
    import numpy as np
    from PIL import Image
    x0 = min(r['bbox'][0] for r in RO); y0 = min(r['bbox'][1] for r in RO); x1 = max(r['bbox'][2] for r in RO); y1 = max(r['bbox'][3] for r in RO)
    w, h = x1 - x0, y1 - y0; k = LONG / max(w, h); W, Hh = round(w*k), round(h*k)
    spill = [r['dump'] for r in RN if r['bbox'][0] < x0 or r['bbox'][1] < y0 or r['bbox'][2] > x1 or r['bbox'][3] > y1]
    for r in RN:
        Image.open('%s/raw/%s/%s_%05d.png' % (M, S, S, r['dump'])).crop((x0, y0, x1, y1)).resize((W, Hh), Image.LANCZOS).save('%s/frames/%s/hrdmov_%s_%05d.png' % (M, S, S, r['dump']), optimize=True)
    RA = sorted(RO + RN, key=lambda r: r['dump'])
    with open('%s/frames/%s/frames.csv' % (M, S), 'w') as F:
        F.write('dump,t_d,v_rms_kms,dTrms,dIrms,T_clip_frac,vr_clip_frac\n')
        for r in RA: F.write('%d,%.5f,%.4f,%.6f,%.6f,%.5f,%.5f\n' % (r['dump'], r['t']/86400, r['vrms'], r['dTrms'], r['dIrms'], r['T_clip'], r['vr_clip']))
    f = '%s/frames/%s/scale_mov.txt' % (M, S); s = open(f).read(); import re
    s = re.sub(r'frames \d+ \(dumps [^)]*\)', 'frames %d (dumps %d..%d; 02g %d + 02h %d in-between)' % (len(RA), RA[0]['dump'], RA[-1]['dump'], len(RO), len(RN)), s)
    open(f, 'w').write(s); print('SCALE', s.strip(), flush=True)
    print('NEW %s: %d rendered, missing %s, window (%d, %d, %d, %d) k %.6f size %dx%d, spill over the 02g window (clipped): %s' % (S, len(RN), miss or 'none', x0, y0, x1, y1, k, W, Hh, spill or 'none'), flush=True)
