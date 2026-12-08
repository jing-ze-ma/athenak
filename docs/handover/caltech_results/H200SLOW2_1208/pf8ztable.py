# pf8ztable.py (TASK 08z): run x {P1, P0, P2}: Pass A timing + hst bitwise vs P1; Pass B kernel timer (rank 0 stdout summary in the log); writes OUT/PF_tables.md + copies raw text
import glob, os, re, filecmp, shutil
Y = '/resnick/groups/carnegie_poc/jingze/pf_1208'
OUT = '/resnick/groups/carnegie_poc/jingze/wt_bsgnote1101/docs/handover/caltech_results/H200SLOW2_1208'
RUN = {1: 't9l62 rst 5986 -> 6006 (4 H200)', 2: 'm35mms rst 26465 -> 26485 (4 H200)', 3: 'bsg_sp fresh 30 cyc (1 H200)', 4: 'm35mms fresh 30 cyc (1 H200)'}
ARMS = ['P1', 'P0', 'P2']
def info(d):
    if not os.path.isfile(d + '/log'): return None
    log = open(d + '/log', errors='replace').read(); rl = open(d + '/run.log').read()
    el = [(float(e[0]), int(e[1])) for e in re.findall(r'^elapsed=(\S+) cycle=(\d+)', log, re.M)]
    m = re.findall(r'rc=(\d+)', rl)
    r = {'rc': m[-1] if m else '?', 'cw': log.count('CLEAN WARNING'), 'fatal': log.count('### FATAL'), 'md5': (re.search(r'BIN (\w{8})', rl) or [0, '?'])[1] if re.search(r'BIN (\w{8})', rl) else '?'}
    if len(el) > 6:
        c0 = el[0][1]; e5 = [e for e in el if e[1] == c0 + 5]
        r['main'] = el[-1][0] - el[0][0]; r['steady'] = (el[-1][0] - e5[0][0])/(el[-1][1] - c0 - 5) if e5 else float('nan')
    return r
def kt(d):
    f = d + '/log'
    if not os.path.isfile(f): return {}
    L = open(f, errors='replace').read().splitlines(); K = {}; sec = None
    for i, l in enumerate(L):
        if l.startswith('Regions'): sec = 'R'
        elif l.startswith('Kernels'): sec = 'K'
        elif l.startswith('Summary'): sec = None
        elif l.startswith('- ') and sec == 'K' and i + 1 < len(L):
            p = L[i + 1].split()
            try: K[l[2:].strip()] = dict(tot=float(p[1]), calls=int(p[2]), per=float(p[3]))
            except Exception: pass
    return K
def same(d0, d1):
    hs = sorted(os.path.basename(h) for h in glob.glob(d0 + '/*.hst'))
    if not hs: return 'no hst'
    return 'SAME' if all(os.path.isfile(f'{d1}/{h}') and filecmp.cmp(f'{d0}/{h}', f'{d1}/{h}', shallow=False) for h in hs) else 'DIFF'
o = ['# Pass A (no tool): main s / steady s/cyc (after 5 cycles) / rc-CW-FATAL; ratio = steady vs P1; hst = hydro+user bitwise vs P1',
     '| run | P1 (prefetch 1) | P0 (0, as C3) | P2 (2, upwind only) | P0/P1 | P2/P1 | hst P0 vs P1 | hst P2 vs P1 | Pass B shell_int s/call P1 / P0 / P2 | Pass B shell_edge s/call P1 / P0 / P2 |', '|' + '---|' * 10]
for n in RUN:
    R = {a: info(f'{Y}/A/run{n}/{a}') for a in ARMS}; KB = {a: kt(f'{Y}/B/run{n}/{a}') for a in ARMS}
    f = lambda r: f"{r['main']:.1f} / {r['steady']:.4f} / {r['rc']}-{r['cw']}-{r['fatal']}" if r and 'main' in r else ('missing' if not r else f"FAIL rc {r['rc']} FATAL {r['fatal']}")
    def rat(a):
        try: return f"{R[a]['steady']/R['P1']['steady']:.3f}"
        except Exception: return 'nan'
    pc = lambda k: ' / '.join(f"{KB[a][k]['per']:.3e}" if k in KB[a] else '-' for a in ARMS)
    o.append(f"| {n}: {RUN[n]} | {f(R['P1'])} | {f(R['P0'])} | {f(R['P2'])} | {rat('P0')} | {rat('P2')} | {same(f'{Y}/A/run{n}/P1', f'{Y}/A/run{n}/P0') if R['P0'] else '-'} | {same(f'{Y}/A/run{n}/P1', f'{Y}/A/run{n}/P2') if R['P2'] else '-'} | {pc('vet_vgd_shell_int')} | {pc('vet_vgd_shell_edge')} |")
for n in (1, 3):
    for a in ARMS:
        K = kt(f'{Y}/B/run{n}/{a}')
        if not K: continue
        o.append(f'\n# Pass B run {n} ({RUN[n]}) arm {a}: kernel timer rank 0')
        for k in ('vet_vgd_shell_int', 'vet_vgd_shell_edge'):
            if k in K: o.append(f"{k}: calls {K[k]['calls']} total {K[k]['tot']:.4f} s per call {K[k]['per']:.3e} s")
        o.append('| kernel | calls | total s | s/call |'); o.append('|---|---|---|---|')
        for k, v in sorted(K.items(), key=lambda kv: -kv[1]['tot'])[:10]: o.append(f"| {k[:100]} | {v['calls']} | {v['tot']:.4f} | {v['per']:.3e} |")
        hb = same(f'{Y}/B/run{n}/P1', f'{Y}/B/run{n}/{a}') if a != 'P1' else '-'
        o.append(f'Pass B hst vs Pass B P1: {hb}')
txt = '\n'.join(o); os.makedirs(OUT, exist_ok=True); open(OUT + '/PF_tables.md', 'w').write(txt + '\n'); print(txt)
for p in ('A', 'B'):
    for d in glob.glob(f'{Y}/{p}/run*/P*'):
        t = f"{OUT}/{p}/{d.split('/')[-2]}/{d.split('/')[-1]}"; os.makedirs(t, exist_ok=True)
        for f in glob.glob(d + '/log') + glob.glob(d + '/run.log') + glob.glob(d + '/*.user.hst') + glob.glob(d + '/*.hydro.hst'): shutil.copy(f, t)
for f in ('status', 'dropped.txt', 'pf8z.sh', 'bld.out'):
    if os.path.isfile(f'{Y}/{f}'): shutil.copy(f'{Y}/{f}', OUT)
