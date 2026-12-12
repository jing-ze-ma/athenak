#!/usr/bin/env python3
"""bt2src.py BIN kpc_rN.txt [ncallers]: resolve the sync_bt section of a kpc census to source lines.
Prints per-cycle count, event, first non-Kokkos frame (file:line function) and the next callers."""
import re, subprocess, sys, collections
B, F = sys.argv[1], sys.argv[2]
NC = int(sys.argv[3]) if len(sys.argv) > 3 else 2
rows, sec = [], None
for l in open(F):
    if l.startswith('== '):
        sec = l.split()[1].rstrip(':')
        continue
    if sec == 'sync_bt' and l.strip():
        m = re.match(r'\s*([\d.]+)\s+\S+\s+(.*?)\s+\|((?:\s+0x[0-9a-f]+)*)\s*$', l)
        if m: rows.append((float(m.group(1)), m.group(2), m.group(3).split()))
addrs = sorted({a for r in rows for a in r[2]})
res = {}
if addrs:
    out = subprocess.run(['addr2line', '-e', B, '-f', '-C', '-i', '-a'] + addrs,
                         stdout=subprocess.PIPE, universal_newlines=True).stdout.splitlines()
    cur = None
    for i, l in enumerate(out):
        if re.fullmatch(r'0x[0-9a-f]+', l):
            cur = int(l, 16); res[cur] = []; fn = None; continue
        if fn is None: fn = l
        else:
            res[cur].append((fn, re.sub(r' \(discriminator \d+\)', '', l))); fn = None
def short(p): return re.sub(r'^.*?/src/(?!.*?/src/)', '', p) if '/src/' in p else p
def frames(al):
    fr = []
    for a in al:
        for fn, loc in res.get(int(a, 16), []):
            fr.append((fn, loc))
    return fr
agg = collections.defaultdict(float)
for n, ev, al in rows:
    fr = [f for f in frames(al) if '/kokkos/' not in f[1] and 'kpc' not in f[1] and not re.match(r'^(void |bool |int |double |auto |unsigned |std::\S+ )?Kokkos::', f[0]) and not f[1].startswith('Kokkos_')]
    site = ' <- '.join('%s (%s)' % (short(loc), fn.split('(')[0][-60:]) for fn, loc in fr[:1 + NC])
    agg[(ev, site)] += n
for (ev, site), n in sorted(agg.items(), key=lambda x: -x[1]):
    print('%9.2f  %s\n           @ %s' % (n, ev[:150], site))
