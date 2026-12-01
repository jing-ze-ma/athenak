# kgap.py SQLITE: per Kokkos label: kernels, kernel time, median; GPU idle gap before each kernel (by the label after the gap)
import sqlite3, sys, collections, bisect, statistics
c = sqlite3.connect(sys.argv[1])
s = {r[0]: r[1] for r in c.execute("select id, value from StringIds")}
# NVTX push/pop ranges per thread (Kokkos connector): stack-free, take the innermost range containing t
rng = collections.defaultdict(list)
for st, en, tid, txt, tx in c.execute("select start, end, globalTid, text, textId from NVTX_EVENTS where eventType in (59, 60) and end is not null"):
    rng[tid].append((st, en, txt if txt else s.get(tx, '?')))
for t in rng: rng[t].sort()
keys = {t: [x[0] for x in v] for t, v in rng.items()}
def lab(tid, t):
    v = rng.get(tid)
    if not v: return '?'
    i = bisect.bisect_right(keys[tid], t) - 1
    while i >= 0 and i > len(v) - 1 - 10**9:
        if v[i][1] >= t: return v[i][2]
        i -= 1
        if i < bisect.bisect_right(keys[tid], t) - 50: break
    return '?'
launch = {r[0]: (r[1], r[2]) for r in c.execute("select correlationId, start, globalTid from CUPTI_ACTIVITY_KIND_RUNTIME")}
ks = list(c.execute("select start, end, correlationId from CUPTI_ACTIVITY_KIND_KERNEL order by start"))
cyc = sum(1 for v in rng.values() for x in v if 'star_hist_row' in x[2])
print("kernels", len(ks), "cycles(star_hist_row)", cyc)
nk = collections.Counter(); kt = collections.Counter(); gap = collections.Counter(); durs = collections.defaultdict(list)
prev = None; span0 = ks[0][0]; busy = 0
for st, en, cid in ks:
    l = lab(*launch[cid][::-1]) if cid in launch else '?'
    nk[l] += 1; kt[l] += en - st; durs[l].append(en - st)
    if prev is not None and st > prev: gap[l] += st - prev
    busy += max(0, en - max(st, prev or st)); prev = max(prev or en, en)
span = prev - span0; C = max(cyc, 1)
print("span %.3f s busy %.3f idle %.3f per cycle" % (span/1e9/C, busy/1e9/C, (span-busy)/1e9/C))
print("%-28s %8s %9s %9s %8s" % ("label", "k/cyc", "kern s", "gap s", "med us"))
for l, g in sorted(gap.items(), key=lambda x: -x[1])[:30]:
    print("%-28s %8.1f %9.4f %9.4f %8.1f" % (l[:28], nk[l]/C, kt[l]/1e9/C, g/1e9/C, statistics.median(durs[l])/1e3))
