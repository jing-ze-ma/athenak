# lt8zdtable.py (TASK 08zd): (a) LT vs REF panel, (b)/(c1)/(c2) straight vs rst+restart (hst rows matched on equal time strings), c1/c2 straight vs (b) straight; copies raw text to OUT
import glob, os, re, shutil
Y = '/resnick/groups/carnegie_poc/jingze/lt_1208'
OUT = '/resnick/groups/carnegie_poc/jingze/wt_bsgnote1101/docs/handover/caltech_results/LITTRI_1208'
def rows(p): return [l.split() for l in open(p) if not l.startswith('#') and l.strip()]
def info(d):
    if not os.path.isfile(d + '/log'): return None
    log = open(d + '/log', errors='replace').read(); rl = open(d + '/run.log').read()
    el = [(float(e[0]), int(e[1])) for e in re.findall(r'^elapsed=(\S+) cycle=(\d+)', log, re.M)]
    m = re.findall(r'rc=(\d+)', rl)
    r = {'rc': m[-1] if m else '?', 'cw': log.count('CLEAN WARNING'), 'fatal': log.count('### FATAL'), 'dtr': log.count('DT_RETRY'),
         'segv': len(re.findall(r'segmentation|signal 11|SIGSEGV', log, re.I)), 'dirset': log.count('vet_gd direction set'), 'bring': len(re.findall(r'band_ring', log)), 'fb': len(re.findall(r'CLEAN WARNING[^\n]*stage fallback', log))}
    if len(el) > 1:
        c0 = el[0][1]; r['main'] = el[-1][0] - el[0][0]; r['n'] = el[-1][1] - c0; e5 = [e for e in el if e[1] == c0 + 5]
        r['steady'] = (el[-1][0] - e5[0][0])/(el[-1][1] - c0 - 5) if e5 and el[-1][1] > c0 + 5 else r['main']/max(r['n'], 1)
    pk = 0
    if os.path.isfile(d + '/smi.txt'):
        for l in open(d + '/smi.txt'):
            p = [x.strip() for x in l.split(',')]
            if p and p[-1].isdigit(): pk = max(pk, int(p[-1]))
    r['peak'] = pk
    return r
def cmp(da, dbs, bytime):
    out = []
    for kind in ('hydro', 'user'):
        fa = glob.glob(f'{da}/*.{kind}.hst'); fb = sum((glob.glob(f'{x}/*.{kind}.hst') for x in dbs), [])
        if not fa or not fb: out.append(f'{kind}: missing'); continue
        A = rows(fa[0])
        if bytime:
            B = {}
            for f in fb:
                for rr in rows(f): B.setdefault(rr[0], rr)
            Ak = [(rr[0], rr) for rr in A]
        else:
            B = {str(i): rr for i, rr in enumerate(rows(fb[0]))}; Ak = [(str(i), rr) for i, rr in enumerate(A)]
        first = None; mx = 0.0; n = 0
        for i, (k, ra) in enumerate(Ak):
            rb = B.get(k)
            if rb is None: continue
            n += 1
            if ra != rb:
                if first is None: first = (i, ra[0])
                for x, y in zip(ra, rb):
                    try:
                        fx, fy = float(x), float(y)
                        if fx != fy: mx = max(mx, abs(fx - fy)/max(abs(fx), 1e-300))
                    except ValueError: pass
        s = 'SAME' if first is None and n == len(Ak) else ('DIFF' if first else f'rows matched {n}/{len(Ak)}')
        out.append(f'{kind}: {s}' + (f' (first diff row {first[0]}, t {first[1]}, max rel {mx:.2e})' if first else ''))
    return '; '.join(out)
fmt = lambda r: (f"{r['main']:.1f} / {r['steady']:.4f} / {r['peak']} / rc{r['rc']} CW{r['cw']} F{r['fatal']} DTR{r['dtr']} dirset{r['dirset']} ring{r['bring']}" + (f" SEGV{r['segv']}" if r['segv'] else '') if r and 'main' in r else (f"FAIL rc{r['rc']} F{r['fatal']} SEGV{r['segv']} peak {r['peak']} dirset{r['dirset']} ring{r['bring']}" if r else 'missing'))
o = ['## (a) panel 30 cyc, no keys (main s / steady s/cyc / peak MiB per GPU / flags); hst LT vs REF by row (row = cycle)',
     '| deck | REF 20de0531f | LT aed970ba5 | LT/REF steady | hst LT vs REF |', '|---|---|---|---|---|']
for s in ('bsg_sp', 'deckL', 'm35mms', 't9l62'):
    R, L = info(f'{Y}/a/{s}/REF'), info(f'{Y}/a/{s}/LT')   # 08zx: panel is LT aed970ba5 vs REF
    try: rt = f"{L['steady']/R['steady']:.3f}"
    except Exception: rt = 'nan'
    o.append(f"| {s} | {fmt(R)} | {fmt(L)} | {rt} | {cmp(f'{Y}/a/{s}/LT', [f'{Y}/a/{s}/REF'], False)} |")
o += ['\n## (b)/(c1)/(c2) prod rst, 4 H200: straight +4 vs b1 (+2, final rst) + b2 (restart +2); hst rows matched on equal time',
      '| case | star | arm | straight +2 | b1 (+1, rst) | b2 (restart +1) | straight vs b1+b2 | straight vs (b) LT straight |  (cells: main s / s/cyc / smi peak MiB per GPU / flags; dirset = vet_gd direction set lines, ring = band_ring lines)', '|---|---|---|---|---|---|---|---|']
for c in ('b', 'c1', 'c2'):
    for s in ('t9l62', 'm35mms'):
        for a in ('LT', 'REF', 'C3', 'LT3', 'R38', 'RT', 'C3A'):
            base = f'{Y}/{c}/{s}/{a}'
            if not os.path.isdir(base): continue
            v = [info(f'{base}/{x}') for x in ('a', 'b1', 'b2')]
            ref = cmp(f'{base}/a', [f'{Y}/b/{s}/LT/a'], True) if c != 'b' else '-'
            o.append(f"| {c} | {s} | {a} | {fmt(v[0])} | {fmt(v[1])} | {fmt(v[2])} | {cmp(f'{base}/a', [f'{base}/b1', f'{base}/b2'], True)} | {ref} |")
o.append('\nstage-fallback CLEAN WARNING lines (c2): ' + ', '.join(f"{a} {x}: {(info(f'{Y}/c2/t9l62/{a}/{x}') or {}).get('fb', '-')}" for a in ('LT3',) for x in ('a', 'b1', 'b2')))
o.append('\n## (d) skipped: no ws66 x2 / bench drag deck for this binary on disk (the beams-1110 / task_1117 decks use pgen rad_m1_beam, absent from the source)')
txt = '\n'.join(o); os.makedirs(OUT, exist_ok=True); open(OUT + '/LITTRI_tables.md', 'w').write(txt + '\n'); print(txt)
for d in glob.glob(f'{Y}/a/*/*') + glob.glob(f'{Y}/c*/*/*/*') + glob.glob(f'{Y}/b/*/*/*'):
    t = OUT + d[len(Y):]; os.makedirs(t, exist_ok=True)
    for f in glob.glob(d + '/log') + glob.glob(d + '/run.log') + glob.glob(d + '/*.hst'): shutil.copy(f, t)
for f in ('status', 'bld.out', 'dropped.txt', 'lt8zd.sh', 'bld2.sh', 'lt8zdtable.py'):
    if os.path.isfile(f'{Y}/{f}'): shutil.copy(f'{Y}/{f}', OUT)
