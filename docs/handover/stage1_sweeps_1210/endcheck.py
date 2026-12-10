# endcheck.py VETT_DIR flipcells_sw1.txt flipcells_sw2.txt RUNS/sw2e2 RUNS/sw2e3: one cycle from sw2's end with 2 | 3
# sweeps: do the cells that flip in sw1 and are quiet in sw2 stand at the solution, or at one end of their flip?
import glob, re, sys
import numpy as np
sys.path.insert(0, sys.argv[1])
import vett


def cells(f):
    return {tuple(int(q) for q in s.split()[:3]) for s in open(f) if s[0] != '#'}


def last(d):
    c = {int(re.search(rb'cycle=\s*(\d+)', open(f, 'rb').read(4096))[1]): f
         for f in glob.glob(d + '/bin/*.vet_e.*.bin') + glob.glob(d + '/bin/*.vet.*.bin')}
    return max(c), vett.read_bin(c[max(c)])['vet_e'].astype(float)


p = sorted(cells(sys.argv[2]) - cells(sys.argv[3]))
(ca, a), (cb, b) = last(sys.argv[4]), last(sys.argv[5])
if ca != cb:
    sys.exit('FATAL: cycles differ: %d, %d' % (ca, cb))
y = np.abs(np.log(b/a))
if not p:
    sys.exit('no cell flips in sw1 and is quiet in sw2')
x = y[tuple(np.array(p).T)]
print('cycle %d: %d cells flip in sw1 and are quiet in sw2; |ln E(3 sweeps)/E(2)| there: median %.1e, 84 %% %.1e, largest '
      '%.2e; > .05: %d = %.1f %%' % (ca, len(p), *np.percentile(x, (50, 84)), x.max(), (x > 0.05).sum(),
                                    100*(x > 0.05).mean()))
print('all cells > .05: %d, largest %.2e at (k, j, i) %s' % ((y > 0.05).sum(), y.max(), tuple(
      int(q) for q in np.unravel_index(y.argmax(), y.shape))))
