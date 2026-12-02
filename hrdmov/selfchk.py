# selfchk.py: last frame (raw 2400 px window, FIXLIM) cropped to its own alpha bbox, resized to hrd3d_1129/out_tau1/hrd3d_<star>_<dump>.png's size, pixel comparison; plus the frames whose alpha bbox touches the 2400 px window edge
import json, glob, numpy as np
from PIL import Image
M = '/resnick/groups/carnegie_poc/jingze/hrdmov_1202'; H = '/resnick/groups/carnegie_poc/jingze/hrd3d_1129/out_tau1'
for s, n in (('bsg', 114), ('m35mms', 480), ('m35zams', 480), ('t9mlt', 249)):
    r = json.load(open('%s/raw/%s/%s_%05d.json' % (M, s, s, n))); b = Image.open('%s/hrd3d_%s_%05d.png' % (H, s, n))
    a = np.asarray(Image.open('%s/raw/%s/%s_%05d.png' % (M, s, s, n)).crop(tuple(r['bbox'])).resize(b.size, Image.LANCZOS)).astype(int); b = np.asarray(b).astype(int)
    m = (a[..., 3] == 255) & (b[..., 3] == 255); d = np.abs(a[..., :3] - b[..., :3]).max(-1)[m]
    edge = sorted(json.load(open(f))['dump'] for f in glob.glob('%s/raw/%s/*.json' % (M, s)) if (lambda q: q[0] <= 0 or q[1] <= 0 or q[2] >= 2400 or q[3] >= 2400)(json.load(open(f))['bbox']))
    line = ('SELFCHK %s %05d vs out_tau1 (own-bbox crop, resized to %dx%d): opaque pixels compared %d; mean |dRGB| %.2f, median %.0f, p99 %.0f, frac > 8 %.4f, frac > 32 %.4f; mean |dalpha| %.3f; '
            'frames whose bbox touches the 2400 px window edge: %s' % (s, n, b.shape[1], b.shape[0], m.sum(), d.mean(), np.median(d), np.percentile(d, 99), (d > 8).mean(), (d > 32).mean(), np.abs(a[..., 3] - b[..., 3]).mean(), edge or 'none'))
    open('%s/frames/%s/selfcheck.txt' % (M, s), 'w').write(line + '\n'); print(line)
