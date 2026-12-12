#!/usr/bin/env python3
"""syn.py REP.sqlite [MARK] [SKIP]: per-cycle CUDA sync census + GPU-idle attribution (SYNCCUT).
Window = from the SKIP-th to the last launch of kernel MARK (substring of the functor's
enclosing function); per-cycle = window / (marks - SKIP).  Every GPU idle gap (between the
end of all earlier GPU work and the next GPU op) is charged to the last host sync call that
returned inside the gap (its kind + the kernels launched before / after it), else 'host'."""
import sqlite3, sys, re, collections, bisect
db = sqlite3.connect(sys.argv[1]); MARK = sys.argv[2] if len(sys.argv) > 2 else 'NewTimeStep'
SKIP = int(sys.argv[3]) if len(sys.argv) > 3 else 1
S = dict(db.execute('select id, value from StringIds'))
pat = re.compile(r'([A-Za-z_]\w*)\((?:[^()]|\((?:[^()]|\([^()]*\))*\))*\)(?: const)?::\[lambda')
def kname(d):
    cm = '@C' if 'constant_memory' in d else ''
    m = pat.search(d)
    if m: return m.group(1) + cm
    m = re.search(r'Parallel(?:For|Reduce|Scan)\w*<(?:Kokkos::Impl::CombinedFunctorReducer<)?([\w:]+)', d)
    return (m.group(1).split('::')[-1] if m else d[:50]) + cm
K = {}
for c, s, e, dn in db.execute('select correlationId, start, end, demangledName from CUPTI_ACTIVITY_KIND_KERNEL'):
    K[c] = (s, e, kname(S[dn]))
gpu = [(s, e) for s, e, *_ in K.values()]
for t in ('CUPTI_ACTIVITY_KIND_MEMCPY', 'CUPTI_ACTIVITY_KIND_MEMSET'):
    try: gpu += list(db.execute('select start, end from %s' % t))
    except sqlite3.OperationalError: pass
gpu.sort()
api = list(db.execute('select start, end, nameId, globalTid, correlationId from CUPTI_ACTIVITY_KIND_RUNTIME order by start'))
api = [(s, e, S[n], t, c) for s, e, n, t, c in api]
marks = sorted(K[c][0] for c in K if MARK in K[c][2])
if len(marks) <= SKIP: sys.exit('marks %d' % len(marks))
w0, w1 = marks[SKIP], marks[-1]; nc = len(marks) - 1 - SKIP
print('# %s window marks %d..%d = %d cycles, %.4f s/cycle' % (sys.argv[1], SKIP, len(marks) - 1, nc, (w1 - w0) / nc * 1e-9))
SYNC = ('cudaDeviceSynchronize', 'cudaStreamSynchronize', 'cudaEventSynchronize', 'cudaFree', 'cudaMemcpy', 'cudaMemcpyAsync', 'cudaMalloc')
# per thread: previous / next launch name around each API call
last = {}; ctx = []
for i, (s, e, n, t, c) in enumerate(api):
    if n.startswith('cudaLaunchKernel') and c in K: last[t] = K[c][2]
    ctx.append(last.get(t, '-'))
nxt = [None] * len(api); nl = {}
for i in range(len(api) - 1, -1, -1):
    s, e, n, t, c = api[i]
    nxt[i] = nl.get(t, '-')
    if n.startswith('cudaLaunchKernel') and api[i][4] in K: nl[t] = K[api[i][4]][2]
cnt = collections.Counter(); tim = collections.Counter(); site = collections.Counter(); stim = collections.Counter()
ends = []
for i, (s, e, n, t, c) in enumerate(api):
    if not (w0 <= s < w1): continue
    cnt[n] += 1; tim[n] += e - s
    if n.split('_v')[0] in SYNC:
        site[(n, ctx[i], nxt[i])] += 1; stim[(n, ctx[i], nxt[i])] += e - s; ends.append((e, n, ctx[i], nxt[i]))
ends.sort(); ee = [x[0] for x in ends]
print('\n== API calls per cycle (count, host s)')
for n, v in cnt.most_common(): print('%9.1f %8.4f  %s' % (v / nc, tim[n] / nc * 1e-9, n))
# idle gaps
idle = collections.Counter(); gap_n = collections.Counter(); busy_end = None; tot_idle = 0; busy = 0
for s, e in gpu:
    if e < w0 or s > w1: continue
    if busy_end is not None and s > busy_end:
        g = s - busy_end; tot_idle += g
        j = bisect.bisect_right(ee, s) - 1
        key = ('host', '-', '-')
        if j >= 0 and ends[j][0] > busy_end: key = ends[j][1:]
        idle[key] += g; gap_n[key] += 1
    busy_end = e if busy_end is None else max(busy_end, e)
print('\n== GPU idle %.4f s/cycle of %.4f; by the sync that returned in the gap (s/cycle, gaps/cycle, kind | after > before)' % (tot_idle / nc * 1e-9, (w1 - w0) / nc * 1e-9))
for k, v in idle.most_common(60): print('%8.4f %7.1f  %s | %s > %s' % (v / nc * 1e-9, gap_n[k] / nc, k[0], k[1], k[2]))
print('\n== sync call sites per cycle (count, host s | after > before)')
for k, v in site.most_common(80): print('%8.1f %8.4f  %s | %s > %s' % (v / nc, stim[k] / nc * 1e-9, k[0], k[1], k[2]))
