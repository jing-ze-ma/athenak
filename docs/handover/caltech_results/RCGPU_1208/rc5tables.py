# rc5tables.py (TASK 09ac; from rc3tables.py): Table 3 (prod-res C ca15db31d vs old trunk 510d9111c, 4 H200, C T T C) and the 2 h rehearsal; writes OUT/RCGPU3_tables.md + text copies (subfolders t3/, reh/)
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
o = ['## Table 3b (09ac): C arms on athena_ctrunk_2282a8ac3 (route 1 corrected) x2 vs the Table 3 old-trunk T arms (r38 510d9111c, 2T/3T), prod-res 4 H200, fresh ICs, 30 cycles; steady s/cycle over cycles 2..29; device Cuda-space peak MiB/GPU',
     '| star | C1 s/cyc / peak | C2 | T 2T | T 3T | C mean | T mean | C/T s/cyc | C/T peak | ca15db31d C/T s/cyc (Table 3) | rc/CW/FATAL (C1 C2) |', '|' + '---|' * 11]
for s in ('bsg', 'm35mms', 't9l62', 'm35zams'):
    C = [info(f'{R}/t5/{s}/{a}') for a in ('1C', '2C')]; T = [info(f'{R}/t3/{s}/{a}') for a in ('2T', '3T')]; O = [info(f'{R}/t3/{s}/{a}') for a in ('1C', '4C')]
    cell = lambda r: f"{r['steady']:.4f} / {r['peak']:.0f}" if r else 'missing'
    mean = lambda L, k: S.mean([x[k] for x in L if x and x[k] == x[k]]) if any(L) else float('nan')
    cm, tm, om = mean(C, 'steady'), mean(T, 'steady'), mean(O, 'steady'); cp, tp = mean(C, 'peak'), mean(T, 'peak')
    fl = ' '.join(f"{x['rc']}/{len(x['cw'])}/{x['fatal']}" if x else '-' for x in C)
    o.append(f"| {s} | {cell(C[0])} | {cell(C[1])} | {cell(T[0])} | {cell(T[1])} | {cm:.4f} | {tm:.4f} | {cm/tm:.3f} | {cp/tp:.3f} | {om/tm:.3f} | {fl} |")
o += ['\n## 2 h rehearsal: athena_ctrunk_2282a8ac3 + swap deck, fresh IC, 4 H200, STOP file after 7200 s',
      '| star | rc | end | CW | FATAL | DT_RETRY | cycles | sim time | dt first / min / median / last | res_E max / last (cycles>=1) | res_p max / last (cycles>=1) | device peak | steady s/cyc |', '|' + '---|' * 13]
for s in ('bsg', 'm35mms'):
    d = f'{R}/reh_228/{s}'; r = info(d)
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
txt = '\n'.join(o); os.makedirs(OUT3, exist_ok=True); open(OUT3 + '/RCGPU5_2282a8ac3_tables.md', 'w').write(txt + '\n'); print(txt)
for d in glob.glob(R + '/t5/*/*') + glob.glob(R + '/reh_228/*'):
    t = OUT3 + d[len(R):]; os.makedirs(t, exist_ok=True)
    for f in glob.glob(d + '/run.log') + glob.glob(d + '/*.hst') + glob.glob(d + '/log'):
        if os.path.getsize(f) < 1e6: shutil.copy(f, t)   # files > 1 MB stay outside the git worktree (coordinator 09ae)
for f in ('status', 'rc5.sh', 'rc5tables.py', 'bld_2282a8ac3.out', 'dropped.txt'):
    if os.path.isfile(f'{R}/{f}'): shutil.copy(f'{R}/{f}', OUT3)
