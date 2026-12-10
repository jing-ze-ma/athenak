# endcheck.py VETT_DIR flipcells_sw1.txt flipcells_sw2.txt RUNS/sw2e2 RUNS/sw2e3: one cycle from sw2's end with 2 | 3
# sweeps: do the cells that flip in sw1 and are quiet in sw2 (cycles 17-24) stand at the solution, or at one end of
# their flip?  d = |ln E(3 sweeps)/E(2 sweeps)|; judged at shells < 160.  Writes endcells.txt (every such cell)
import glob, re, sys
import numpy as np
sys.path.insert(0, sys.argv[1])
import vett


def cells(f):
    return {tuple(int(q) for q in s.split()[:3]): s.split()[3:] for s in open(f) if s[0] != '#'}


def last(d):
    c = {int(re.search(rb'cycle=\s*(\d+)', open(f, 'rb').read(4096))[1]): f
         for f in glob.glob(d + '/bin/*.vet_e.*.bin') + glob.glob(d + '/bin/*.vet.*.bin')}
    return max(c), vett.read_bin(c[max(c)])['vet_e'].astype(float)


s1, s2 = cells(sys.argv[2]), cells(sys.argv[3])
p = sorted(set(s1) - set(s2))
(ca, a), (cb, b) = last(sys.argv[4]), last(sys.argv[5])
if ca != cb:
    sys.exit('FATAL: cycles differ: %d, %d' % (ca, cb))
d = np.abs(np.log(b/a))
for nm, q in (('shell < 160 (judged)', [c for c in p if c[2] < 160]), ('shell >= 160', [c for c in p if c[2] >= 160])):
    if not q:
        print(nm + ': no cell flips in sw1 and is quiet in sw2')
        continue
    x = d[tuple(np.array(q).T)]
    print('%s, cycle %d: %d cells flip in sw1 and are quiet in sw2; d median %.1e, 84 %% %.1e, largest %.2e; d < .05 in %d '
          '= %.1f %%%s' % (nm, ca, len(q), *np.percentile(x, (50, 84)), x.max(), (x < 0.05).sum(), 100*(x < 0.05).mean(),
                          '' if '>=' in nm else (': SAME SOLUTION' if (x < 0.05).mean() >= 0.9 else ': NOT A CURE')))
print('all cells: d > .05 in %d, largest %.2e at (k, j, i) %s' % ((d > 0.05).sum(), d.max(), tuple(
      int(q) for q in np.unravel_index(d.argmax(), d.shape))))
with open('endcells.txt', 'w') as fo:
    fo.write('# k j i  d  |s| in sw1  chi dr in sw1\n')
    for c in sorted(p, key=lambda c: -d[c]):
        fo.write('%d %d %d %.3e %s %s\n' % (*c, d[c], s1[c][0], s1[c][2]))
