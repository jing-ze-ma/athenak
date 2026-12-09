# vr.py: (3) bsg_sp verbose 0 vs 1 steady s/cycle; (4) rst write wall C 82252e4b9 vs old trunk r38 (bsg_sp, t9l62), from the log
import re, statistics as St, glob, os
I = '/resnick/scratch/jingze/idlecut_1209'
def el(d):
    return {int(c): float(e) for e, c in re.findall(r'^elapsed=(\S+) cycle=(\d+)', open(d + '/log', errors='replace').read(), re.M)}
print('## (3) bsg_sp, binary athena_ctrunk_82252e4b9 (bitwise the same executable as raydopp-rb a5bb7a1e0), 1 H200, 30 cycles; steady s/cycle over cycles 2..29')
V = {}
for a in ('V1a', 'V0a', 'V0b', 'V1b'):
    e = el(f'{I}/verb/bsg_sp_{a}'); V[a] = (e[29] - e[2])/27; print(f'- {a}: {V[a]:.4f}')
v0, v1 = St.mean([V['V0a'], V['V0b']]), St.mean([V['V1a'], V['V1b']])
print(f'verbose 0 mean {v0:.4f}, verbose 1 mean {v1:.4f}, v1/v0 {v1/v0:.4f} ({100*(v1/v0-1):+.2f} %)')
print('\n## (4) rst write wall (output5/dcycle=10, nlim 20: rsts at cycle 0 (startup), 10, 20 and the final one at nlim)')
for s in ('bsg_sp', 't9l62'):
    for b in ('C', 'T'):
        d = f'{I}/rst/{s}_{b}'; e = el(d); log = open(d + '/log', errors='replace').read()
        dl = {c: e[c] - e[c - 1] for c in e if c - 1 in e}
        base = St.median([v for c, v in dl.items() if c not in (1, 10, 11, 20, 21) and c > 2])
        jumps = {c: dl.get(c, float('nan')) - base for c in (10, 11, 20, 21)}
        wr = re.findall(r'^<restart> (\S+): (.*?) written at ([0-9.]+) s', log, re.M)
        last = {}
        for f, what, t in wr: last[f] = (what, float(t))
        sizes = re.findall(r'^-\S+\s+\d+\s+\S+\s+\S+\s+(\d+)\s+\S+\s+(\S+\.rst)$', open(d + '/run.log').read(), re.M)
        print(f'### {s} {b} ({"82252e4b9" if b == "C" else "r38 510d9111c"}): normal cycle {base:.3f} s; extra wall at the write cycles: ' + ', '.join(f'cycle {c} {v:+.2f} s' for c, v in jumps.items()))
        if last: print('  rad_vet writer progress lines (last per file): ' + '; '.join(f'{os.path.basename(f)} {w} {t:.1f} s' for f, (w, t) in last.items()))
        else: print('  (no "<restart> ... written at" lines: old trunk; the extra cycle wall is the measure)')
        if sizes: print('  rst sizes: ' + ', '.join(f'{n} {int(z)/1e9:.1f} GB' for z, n in sizes))
