# rc3tables.py (TASK 09v): Table 3 (prod-res C ca15db31d vs old trunk 510d9111c, 4 H200, C T T C) and the 2 h rehearsal; writes OUT/RCGPU3_tables.md + text copies (subfolders t3/, reh/)
import glob, os, re, shutil, statistics as S
exec(open('/resnick/groups/carnegie_poc/jingze/rcgpu_1208/rctables.py').read().split("o = ['## Table 1")[0])
OUT3 = OUT
def hstcol(d, name):
    u = glob.glob(d + '/*.user.hst')
    if not u: return []
    cols, rows = None, []
    for l in open(u[0]):
        if l.startswith('#') and '[1]=' in l: cols = [c.split('=')[1] for c in l[1:].split()]
        elif not l.startswith('#') and l.strip(): rows.append(l.split())
    if not cols or name not in cols: return []
    i = cols.index(name); return [(float(r[0]), float(r[i])) for r in rows]
o = ['## Table 3: production resolution, 4 H200, fresh ICs (fresh_prod_1120), 30 cycles, arms C T T C; C = athena_ctrunk_ca15db31d (route 1, reverted) + swap decks, T = athena_r38_510d9111c + prodaudit decks (panel keys); steady s/cycle over cycles 2..29; device peak = Kokkos Cuda-space high water (MiB/GPU)',
     '| star | 1C s/cyc / peak | 2T | 3T | 4C | C mean s/cyc | T mean s/cyc | C/T s/cyc | C/T peak | rc/CW/FATAL (1C 2T 3T 4C) |', '|' + '---|' * 10]
for s in ('bsg', 'm35mms', 't9l62', 'm35zams'):
    A = {a: info(f'{R}/t3/{s}/{a}') for a in ('1C', '2T', '3T', '4C')}
    cell = lambda r: f"{r['steady']:.4f} / {r['peak']:.0f}" if r else 'missing'
    def mean(keys, k):
        v = [A[a][k] for a in keys if A[a] and A[a][k] == A[a][k]]; return S.mean(v) if v else float('nan')
    cm, tm = mean(('1C', '4C'), 'steady'), mean(('2T', '3T'), 'steady'); cp, tp = mean(('1C', '4C'), 'peak'), mean(('2T', '3T'), 'peak')
    fl = ' '.join(f"{A[a]['rc']}/{len(A[a]['cw'])}/{A[a]['fatal']}" if A[a] else '-' for a in ('1C', '2T', '3T', '4C'))
    o.append(f"| {s} | {cell(A['1C'])} | {cell(A['2T'])} | {cell(A['3T'])} | {cell(A['4C'])} | {cm:.4f} | {tm:.4f} | {cm/tm if tm else float('nan'):.3f} | {cp/tp if tp else float('nan'):.3f} | {fl} |")
    for a in ('1C', '2T', '3T', '4C'):
        if A[a] and A[a]['cw']: o.append(f'  CW {s} {a}: ' + ' || '.join(l[:150] for l in A[a]['cw'][:3]))
o += ['\n## 2 h rehearsal: athena_ctrunk_ca15db31d (route 1, reverted) + swap deck, fresh IC, 4 H200, STOP file after 7200 s',
      '| star | rc | end | CW | FATAL | DT_RETRY | cycles | sim time | dt first / min / median / last | res_E max / last (cycles>=1) | res_p max / last (cycles>=1) | device peak | steady s/cyc |', '|' + '---|' * 13]
for s in ('bsg', 'm35mms', 't9l62', 'm35zams'):
    d = f'{R}/reh/{s}'; r = info(d)
    if not r: o.append(f'| {s} | missing |'); continue
    log = open(d + '/log', errors='replace').read(); end = (re.search(r'Terminating on [a-z ]+|stop requested \([^)]*\)', log) or [None])
    end = end.group(0) if hasattr(end, 'group') else '-'
    cs = sorted(r['el']); dts = [r['el'][c][1] for c in cs if c >= 1]; t_end = re.findall(r'^elapsed=\S+ cycle=\d+ time=(\S+)', log, re.M)
    bk = [(int(c), float(e), float(p)) for c, e, p in r['books'] if int(c) >= 1]
    be = f"{max(abs(x[1]) for x in bk):.2e} / {bk[-1][1]:.2e}" if bk else '-'; bp = f"{max(abs(x[2]) for x in bk):.2e} / {bk[-1][2]:.2e}" if bk else '-'
    st_ = (r['el'][cs[-1]][0] - r['el'][2][0])/(cs[-1] - 2) if 2 in r['el'] and cs[-1] > 2 else float('nan')
    dtx = f"{dts[0]:.4e} / {min(dts):.4e} / {S.median(dts):.4e} / {dts[-1]:.4e}" if dts else '-'
    o.append(f"| {s} | {r['rc']} | {end} | {len(r['cw'])} | {r['fatal']} | {r['dtr']} | {cs[-1] if cs else '-'} | {t_end[-1] if t_end else '-'} | {dtx} | {be} | {bp} | {r['peak']:.0f} | {st_:.4f} |")
    lt = hstcol(d, 'L_top')
    if lt:
        idx = sorted(set([0] + [int(k*(len(lt)-1)/6) for k in range(1, 7)]))
        o.append(f'  L_top {s} (time: value): ' + ', '.join(f'{lt[i][0]:.4e}: {lt[i][1]:.4e}' for i in idx))
    for l in r['cw'][:5]: o.append(f'  CW {s}: {l[:200]}')
txt = '\n'.join(o); os.makedirs(OUT3, exist_ok=True); open(OUT3 + '/RCGPU3_tables.md', 'w').write(txt + '\n'); print(txt)
for d in glob.glob(R + '/t3/*/*') + glob.glob(R + '/reh/*'):
    t = OUT3 + d[len(R):]; os.makedirs(t, exist_ok=True)
    for f in glob.glob(d + '/run.log') + glob.glob(d + '/*.hst') + glob.glob(d + '/log'):
        if os.path.getsize(f) < 200e6: shutil.copy(f, t)
for f in ('status', 'rc3.sh', 'rc3tables.py', 'bld_ca15db31d.out', 'dropped.txt'):
    if os.path.isfile(f'{R}/{f}'): shutil.copy(f'{R}/{f}', OUT3)
