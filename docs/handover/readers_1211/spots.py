# spots.py VETT_DIR C0 LAST NAME=DIR[,DIR2] ...  (rd.py beside it): replaces ONESTATE_1210/spots.py and NEXTFLUX_1210/spot2e.py
# (AUDITF3 12-11).  For each run (a restart chain of directories) and each box of rd.BOX (BOXES=seam,spot2s,spot2e by default):
# per 8-cycle window w .. w+7 (w = 1, 9, ...; cycles counted from C0), the largest step |ln E_n - ln E_n-1| over the box
# (S, the step into cycle 1 from cycle 0 included) and the turn in degrees per cycle of the box's detrended E over the window
# and the 8 cycles before (spots.py's method).  Every cycle 0 .. LAST must be there (rd.dumps stops otherwise); a window
# shorter than 8 steps (the last one, if LAST is not a multiple of 8) is marked "partial".  DIRs of a restart chain must include the
# directory with cycle C0's dump (the run that wrote the restart).  Box names: spot2s = c140's
# "spot 2" (k 18-42, j 44-68, shells 407-431), spot2e = 09i1 rule (e)'s second spot (k 8-52, j 34-78, shells 380-460).
import os, sys
import numpy as np
sys.path[:0] = [sys.argv[1], os.path.dirname(os.path.abspath(__file__))]
import vett, rd
c0, last = int(sys.argv[2]), int(sys.argv[3])
boxes = os.environ.get('BOXES', 'seam,spot2s,spot2e').split(',')
for a in sys.argv[4:]:
    name, ds = a.split('=')
    f = {**rd.dumps(ds.split(','), 'vet', c0), **rd.dumps(ds.split(','), 'vet_e', c0)}
    miss = [c for c in range(0, last + 1) if c not in f]
    if miss:
        sys.exit('%s: no E at cycles %s' % (name, miss[:20]))
    B = {q: [] for q in boxes}
    for c in range(0, last + 1):
        e = np.log(rd.one_cell(vett.read_bin(f[c]))['vet_e'].astype(float))
        for q in boxes:
            B[q].append(rd.box(e, q).copy())
    for q in boxes:
        E = np.array(B[q])
        s = np.abs(np.diff(E, axis=0)).reshape(last, -1).max(1)   # s[n - 1]: the step into cycle n
        o = []
        for w in range(1, last + 1, 8):
            hi = min(w + 7, last)
            X = E[max(w - 8, 0):hi + 1]
            t = np.arange(len(X)) - (len(X) - 1)/2
            T = t[:, None, None, None]
            x = (X - X.mean(0) - T*(T*X).sum(0)/(t**2).sum()).reshape(len(X), -1)
            h = np.hanning(len(X) + 2)[1:-1]
            g = np.linspace(60, 180, 241)
            p = [(np.abs((x*(h*np.exp(-1j*np.deg2rad(v)*np.arange(len(X))))[:, None]).sum(0))**2).sum()
                 for v in g]
            o.append('%d-%d: %.4f (%.0f)%s' % (w, hi, s[w - 1:hi].max(), g[int(np.argmax(p))],
                                               '' if hi - w == 7 else ' partial'))
        print(name, q, 'largest step S (turn in degrees per cycle) |', ' '.join(o), flush=True)
