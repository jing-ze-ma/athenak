# flip1: rule (b) (8-step windows, |s| > .05 less shell median) AND period-2 (whole-run r1 of dlnE < -.5)
# usage: wf3.py RUNDIR VETT_DIR [C0 (first step counted, default 9)] [kappa]
import sys, glob, re, numpy as np
sys.path.insert(0, sys.argv[2]); import vett
d = sys.argv[1]; C0 = int(sys.argv[3]) if len(sys.argv) > 3 else 9
kap = float(sys.argv[4]) if len(sys.argv) > 4 else 1.0
cy = lambda p: int(re.search(rb'cycle=\s*(\d+)', open(p, 'rb').read(4096))[1])
fs = {cy(p): p for p in glob.glob(d+'/bin/*.vet.*.bin')}
cs = [c for c in sorted(fs) if c >= C0-1]
E = np.array([vett.read_bin(fs[c])['vet_e'] for c in cs], float)
dl = np.diff(np.log(np.maximum(E, 1e-300)), axis=0); n = np.array(cs[1:])
med = lambda q: q - np.median(q.reshape(-1, q.shape[-1]), 0)
X = dl.reshape(dl.shape[0], -1); Xc = X - X.mean(0)
r1 = (Xc[:-1]*Xc[1:]).sum(0)/np.maximum((Xc*Xc).sum(0), 1e-300)
r1 = r1.reshape(dl.shape[1:])
tot = 0; totp = 0; smax = 0.; smaxp = 0.; U = np.zeros(dl.shape[1:], bool); rows = []
for w in range(0, dl.shape[0]-7, 8):
    s = np.abs(med(np.mean(((-1.)**n[w:w+8]).reshape(-1, *[1]*(dl.ndim-1))*dl[w:w+8], 0)))
    b = s > .05; bp = b & (r1 < -.5)
    tot += b.sum(); totp += bp.sum(); U |= bp; smax = max(smax, s.max())
    smaxp = max(smaxp, s[bp].max() if bp.any() else 0.)
    rows.append('%d-%d:%d/%d' % (n[w], n[w+7], b.sum(), bp.sum()))
H = {cy(p): p for p in glob.glob(d+'/bin/*.hydro_[uw].*.bin')}
extra = ''
if U.any() and H:
    h = vett.read_bin(H[min(H, key=lambda c: abs(c-cs[0]))]); k = [x for x in h if x.endswith('dens')][0]
    rho = np.asarray(h[k], float); idx = np.nonzero(U)
    extra = ' | p2 cells shells %s, log rho med %.2f' % (np.bincount(idx[-1]).tolist(), np.median(np.log10(rho[idx])))
print('%s rule(b) %d (max %.3f), period-2 %d (max %.3f) in %d cells; windows %s%s' %
      (d.split('/')[-1], tot, smax, totp, smaxp, U.sum(), ' '.join(rows), extra))
