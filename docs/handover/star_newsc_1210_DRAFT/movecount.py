# movecount.py OUT LAST RUN0 RUN [RUN ...]: which cells flip or jump, over the whole stretch after the start-up.
# vet_e every cycle, all runs from one restart.  x_n = ln E_n/E_(n-1) less its shell median.  Windows of 8 cycles from
# SETTLE + 1 (environment, default 16) to LAST (a run that ends earlier: its full windows).  A cell FLIPS in a window if |mean (-1)^n x_n| > .05, it MOVES if one
# |x_n| > .05.  RUN0 gives the scale.  FOOT=A,B in the environment: the foot cells, |E_B/E_A - 1| > .1 after cycle 1.
# Writes OUT_<run>.txt: every cell that flips (in any window).  One E at a time in memory, plus ~8 arrays.
import glob, os, re, sys
import numpy as np
sys.path.insert(0, os.environ.get('VETT_DIR', '.'))
import vett


def dumps(d):
    c = {}
    for v in ('vet', 'vet_e'):
        for f in sorted(glob.glob('%s/bin/*.%s.*.bin' % (d, v))):
            c[int(re.search(rb'cycle=\s*(\d+)', open(f, 'rb').read(4096))[1])] = f
    return c


def E(f):
    return vett.read_bin(f)['vet_e'].astype(float)


out, last, runs = sys.argv[1], int(sys.argv[2]), sys.argv[3:]
D = {d: dumps(d) for d in runs}
c0 = int(os.environ.get('CYCLE0', min(min(q) for q in D.values())))
S0 = int(os.environ.get('SETTLE', 16))
foot = None
if os.environ.get('FOOT'):
    a, b = (dumps(d)[c0 + 1] for d in os.environ['FOOT'].split(','))
    foot = np.abs(E(b)/E(a) - 1) > 0.1
    print('foot cells (|E_B/E_A - 1| > .1 after cycle 1): %d, of them shells < 160: %d' % (foot.sum(),
                                                                                       foot[..., :160].sum()))
for d in runs:
    q = D[d]
    end = min(last, max(q) - c0)
    end -= (end - S0) % 8
    miss = [n for n in range(S0, end + 1) if c0 + n not in q]
    if miss or end < S0 + 8:
        sys.exit('%s: no vet_e at cycles %s after %d (last %d)' % (d, miss, c0, end))
    print('== %s, restart cycle %d, judged cycles %d-%d' % (d, c0, S0 + 1, end))
    e0, s = E(q[c0 + S0]), 0.0
    flip, move = np.zeros(e0.shape, bool), np.zeros(e0.shape, bool)
    smax, big, wmove = np.zeros(e0.shape), np.zeros(e0.shape), np.zeros(e0.shape, bool)
    for n in range(S0 + 1, end + 1):
        e = E(q[c0 + n])
        x, e0 = np.log(e/e0), e
        x -= np.median(x.reshape(-1, x.shape[-1]), 0)
        s = s + (-1)**n*x/8
        big = np.maximum(big, np.abs(x))
        wmove |= np.abs(x) > 0.05
        if (n - S0) % 8 == 0:
            f = np.abs(s) > 0.05
            smax = np.maximum(smax, np.abs(s))
            print('cycles %d-%d: shells < 160: %d flip, %d move; >= 160: %d flip, %d move; largest |s| %.3f%s' % (
                n - 7, n, f[..., :160].sum(), wmove[..., :160].sum(), f[..., 160:].sum(), wmove[..., 160:].sum(),
                np.abs(s).max(), '' if foot is None else '; foot cells: %d flip, %d move' % (
                    f[foot].sum(), wmove[foot].sum())))
            flip |= f
            move |= wmove
            s, wmove = 0.0, np.zeros(e0.shape, bool)
    i = np.nonzero(flip.any((0, 1)))[0]
    print('whole stretch: shells < 160: %d flip, %d move; >= 160: %d flip, %d move; deepest-set flipping shell %s%s' % (
        flip[..., :160].sum(), move[..., :160].sum(), flip[..., 160:].sum(), move[..., 160:].sum(),
        i[0] if len(i) else '-', '' if foot is None or not foot.any() else '; foot cells: %d flip, %d move = %.1f %%' % (
            flip[foot].sum(), move[foot].sum(), 100*move[foot].mean())))
    with open('%s_%s.txt' % (out, os.path.basename(os.path.normpath(d))), 'w') as fo:
        fo.write('# k j i  largest |s|  largest |x_n|  foot cell\n')
        for p in np.argwhere(flip):
            p = tuple(p)
            fo.write('%d %d %d %.3f %.3f %d\n' % (*p, smax[p], big[p], foot is not None and foot[p]))
    sys.stdout.flush()
