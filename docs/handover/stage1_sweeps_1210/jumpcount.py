# jumpcount.py VETT_DIR flipcells_sw1.txt flipcells_sw2.txt C0 RUNS/sw2 [its continuation's folder]: do the cured cells stay
# quiet?  Cured: flips in sw1, not in sw2 (cycles 17-24).  x_n = ln E_n/E_(n-1) less its shell median; a cell jumps if one
# |x_n| > .05 in cycles 25-40 after the restart cycle C0 (32253).  Judged at shells < 160.  Writes jumpcells.txt
import glob, re, sys
import numpy as np
sys.path.insert(0, sys.argv[1])
import vett


def cells(f):
    return {tuple(int(q) for q in s.split()[:3]) for s in open(f) if s[0] != '#'}


c0, f = int(sys.argv[4]), {}
for d in sys.argv[5:]:
    for p in sorted(glob.glob(d + '/bin/*.vet.*.bin')) + sorted(glob.glob(d + '/bin/*.vet_e.*.bin')):
        f[int(re.search(rb'cycle=\s*(\d+)', open(p, 'rb').read(4096))[1]) - c0] = p
miss = [n for n in range(24, 41) if n not in f]
if miss:
    sys.exit('FATAL: no vet_e at cycles %s after %d' % (miss, c0))
p = sorted(cells(sys.argv[2]) - cells(sys.argv[3]))
if not p:
    sys.exit('no cell flips in sw1 and is quiet in sw2')
i, X, A = tuple(np.array(p).T), [], []
e0 = vett.read_bin(f[24])['vet_e'].astype(float)
for n in range(25, 41):
    e = vett.read_bin(f[n])['vet_e'].astype(float)
    x, e0 = np.log(e/e0), e
    x -= np.median(x.reshape(-1, x.shape[-1]), 0)
    X.append(x[i])
    b = np.abs(x) > 0.05
    A.append((b[..., :160].sum(), b[..., 160:].sum()))
    print('cycle %d: cured cells that jump %d; all cells, shells < 160: %d, >= 160: %d' % (n, b[i].sum(), *A[-1]))
X = np.abs(np.array(X))
big = X.max(0)
for nm, m in (('shells < 160 (judged)', i[2] < 160), ('shells >= 160', i[2] >= 160)):
    if m.any():
        r = (big[m] > 0.05).mean()
        print('%s: %d cured cells, %d jump in cycles 25-40 = %.1f %%, largest step %.3f%s' % (
            nm, m.sum(), (big[m] > 0.05).sum(), 100*r, big[m].max(),
            '' if '>=' in nm else (': STAY QUIET' if r <= 0.1 else ': DO NOT STAY QUIET')))
    else:
        print('%s: no cured cell' % nm)
with open('jumpcells.txt', 'w') as fo:
    fo.write('# k j i  largest |x_n|  at cycle  number of jumps\n')
    for q in np.argsort(-big):
        fo.write('%d %d %d %.3f %d %d\n' % (*p[q], big[q], 25 + X[:, q].argmax(), (X[:, q] > 0.05).sum()))
