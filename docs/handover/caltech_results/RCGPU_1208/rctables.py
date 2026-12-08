# rctables.py (TASK 09q): Table 1 (C 11e03bfd2 vs old trunk 510d9111c, arms C T T C) and Table 2 (fresh rehearsal); writes OUT/RCGPU_tables.md + copies text
import glob, os, re, shutil, statistics as S
R = '/resnick/groups/carnegie_poc/jingze/rcgpu_1208'
OUT = '/resnick/groups/carnegie_poc/jingze/wt_bsgnote1101/docs/handover/caltech_results/RCGPU_1208'
def devpeak(d):
    pk = 0; files = [f for f in glob.glob(d + '/*.memspace_usage') if 'Cuda' in os.path.basename(f) and 'Host' not in os.path.basename(f)]
    for f in files:
        for l in open(f):
            if l.startswith('#'): continue
            p = l.split()
            if len(p) >= 3: pk = max(pk, float(p[2]))
    return pk, len(files)
def info(d):
    if not os.path.isfile(d + '/log'): return None
    log = open(d + '/log', errors='replace').read(); rl = open(d + '/run.log').read()
    el = {int(c): (float(e), float(dt)) for e, c, dt in re.findall(r'^elapsed=(\S+) cycle=(\d+) time=\S+ dt=(\S+)', log, re.M)}
    m = re.findall(r'rc=(\d+)', rl)
    r = {'rc': m[-1] if m else '?', 'cw': [l for l in log.splitlines() if 'CLEAN WARNING' in l], 'fatal': log.count('### FATAL'), 'dtr': log.count('DT_RETRY'),
         'redo': len(re.findall(r'HRFLUX first-step closure \d+: .*redone', log)), 'books': re.findall(r'^HRFLUX books cycle (\d+) res_E (\S+) res_p (\S+)', log, re.M),
         'bin': (re.search(r'BIN (\w{8})', rl) or [0, '?'])[1] if re.search(r'BIN (\w{8})', rl) else '?', 'el': el}
    r['steady'] = (el[29][0] - el[2][0])/27 if 29 in el and 2 in el else float('nan')
    r['peak'], r['nf'] = devpeak(d)
    return r
o = ['## Table 1: C trunk 11e03bfd2 (C) vs old trunk 510d9111c (T), fresh 30 cycles, arms in order C T T C; steady s/cycle = (elapsed(29) - elapsed(2))/27; device peak = max Kokkos Cuda-space high water over ranks (MiB, kp_memory_usage)',
     '| deck | C sha | GPUs | 1C s/cyc / peak | 2T | 3T | 4C | C mean s/cyc | T mean s/cyc | C/T s/cyc | C/T peak | rc/CW/FATAL (1C 2T 3T 4C) |', '|' + '---|' * 12]
for s, g in (('bsg_sp', '1'), ('m35mms', '1'), ('deckL', '4'), ('t9l62', '4')):
    A = {a: info(f'{R}/t1/{s}/{a}') for a in ('1C', '2T', '3T', '4C')}
    cell = lambda r: f"{r['steady']:.4f} / {r['peak']:.0f}" if r else 'missing'
    def mean(keys, k):
        v = [A[a][k] for a in keys if A[a] and A[a][k] == A[a][k]]; return S.mean(v) if v else float('nan')
    cm, tm = mean(('1C', '4C'), 'steady'), mean(('2T', '3T'), 'steady'); cp, tp = mean(('1C', '4C'), 'peak'), mean(('2T', '3T'), 'peak')
    fl = ' '.join(f"{A[a]['rc']}/{len(A[a]['cw'])}/{A[a]['fatal']}" if A[a] else '-' for a in ('1C', '2T', '3T', '4C'))
    sha = open(f'{R}/t1_{s}.sha').read().strip() if os.path.isfile(f'{R}/t1_{s}.sha') else '?'
    o.append(f"| {s} | {sha} | {g} | {cell(A['1C'])} | {cell(A['2T'])} | {cell(A['3T'])} | {cell(A['4C'])} | {cm:.4f} | {tm:.4f} | {cm/tm if tm else float('nan'):.3f} | {cp/tp if tp else float('nan'):.3f} | {fl} |")
o += ['\n## Table 2: fresh-start rehearsal on 11e03bfd2, C swap decks, 50 cycles from the fresh_prod_1120 ICs, 4 H200',
      '| star | C sha | rc | CW | FATAL | DT_RETRY | cycle-0 redo lines | dt first / min / last | HRFLUX books last res_E, res_p (max abs) | device peak MiB/GPU | steady s/cyc |', '|' + '---|' * 11]
for s in ('bsg', 'm35mms', 't9l62', 'm35zams'):
    r = info(f'{R}/t2/{s}')
    if not r: o.append(f'| {s} | missing |'); continue
    dts = [v[1] for c, v in sorted(r['el'].items()) if c >= 1]
    dt = f"{dts[0]:.4e} / {min(dts):.4e} / {dts[-1]:.4e}" if dts else '-'
    bk = r['books']; b = f"{bk[-1][1]}, {bk[-1][2]} (max {max(abs(float(x[1])) for x in bk):.2e}, {max(abs(float(x[2])) for x in bk):.2e})" if bk else '-'
    sha = open(f'{R}/t2_{s}.sha').read().strip() if os.path.isfile(f'{R}/t2_{s}.sha') else '?'
    o.append(f"| {s} | {sha} | {r['rc']} | {len(r['cw'])} | {r['fatal']} | {r['dtr']} | {r['redo']} | {dt} | {b} | {r['peak']:.0f} | {r['steady']:.4f} |")
    for l in r['cw'][:10]: o.append(f'  CW ({s}): {l[:200]}')
if os.path.isfile(R + '/dropped.txt'): o += ['\n## deck lines dropped on removed-key FATALs', open(R + '/dropped.txt').read()]
o += ['\n## bsg C swap deck derivation', open(R + '/decks/bsg_C_trunk.changes.txt').read()]
txt = '\n'.join(o); os.makedirs(OUT, exist_ok=True); open(OUT + '/RCGPU_tables.md', 'w').write(txt + '\n'); print(txt)
for d in glob.glob(R + '/t1/*/*') + glob.glob(R + '/t2/*'):
    t = OUT + d[len(R):]; os.makedirs(t, exist_ok=True)
    for f in glob.glob(d + '/log') + glob.glob(d + '/run.log') + glob.glob(d + '/*.hst'): shutil.copy(f, t)
for f in ('status', 'bld.out', 'rc.sh', 'rctables.py', 'dropped.txt'):
    if os.path.isfile(f'{R}/{f}'): shutil.copy(f'{R}/{f}', OUT)
os.makedirs(OUT + '/decks', exist_ok=True)
for f in glob.glob(R + '/decks/*'): shutil.copy(f, OUT + '/decks')
