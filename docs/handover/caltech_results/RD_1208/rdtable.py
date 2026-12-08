# rdtable.py (TASK 09ak): raydopp b98fabcd8 (2 arms per star) vs the C trunk 2282a8ac3 arms (RCGPU5 t5) and the old-trunk r38 T arms (RCGPU t3); physics vs the 2282a8ac3 arm 1C at the same cycles
import glob, os, re, statistics as St
J = '/resnick/groups/carnegie_poc/jingze'; S = '/resnick/scratch/jingze/rd_1208'; G = J + '/rcgpu_1208'
def peak(d):
    pk = 0
    for f in glob.glob(d + '/*-Cuda.memspace_usage'):
        for l in open(f):
            if not l.startswith('#'):
                p = l.split()
                if len(p) >= 3: pk = max(pk, float(p[2]))
    if os.path.isfile(d + '/peaks.txt'):
        for l in open(d + '/peaks.txt'):
            if '-Cuda.' in l: pk = max(pk, float(l.split()[-1]))
    return pk
def info(d):
    if not os.path.isfile(d + '/log'): return None
    log = open(d + '/log', errors='replace').read(); rl = open(d + '/run.log').read() if os.path.isfile(d + '/run.log') else ''
    el = {int(c): float(e) for e, c in re.findall(r'^elapsed=(\S+) cycle=(\d+)', log, re.M)}
    m = re.findall(r'rc=(\d+)', rl)
    bk = {}
    for c, e, p1, p2, p3 in re.findall(r'^HRFLUX books cycle (\d+) res_E (\S+) res_p (\S+) (\S+) (\S+)', log, re.M):
        bk.setdefault(int(c), []).append(tuple(float(x) for x in (e, p1, p2, p3)))
    return dict(rc=m[-1] if m else '?', cw=log.count('CLEAN WARNING'), fatal=log.count('### FATAL'), steady=(el[29] - el[2])/27 if 29 in el and 2 in el else float('nan'), peak=peak(d), bk=bk, d=d)
def hst(d):
    u = glob.glob(d + '/*.user.hst')
    if not u: return None, []
    cols, rows = None, []
    for l in open(u[0]):
        if l.startswith('#') and '[1]=' in l: cols = [c.split('=')[1] for c in l[1:].split()]
        elif not l.startswith('#') and l.strip(): rows.append([float(x) for x in l.split()])
    return cols, rows
def bkstat(b, c0, c1):
    v = [x for c in range(c0, c1 + 1) for x in b.get(c, [])]
    if not v: return None
    return [max(abs(x[i]) for x in v) for i in range(4)], b[max(c for c in b if c <= c1)][-1]
o = ['## TASK 09ak: raydopp-land b98fabcd8 vs C trunk 2282a8ac3 (RCGPU5 arms, star binary = trunk 89ed5d068) and old trunk r38 510d9111c (RCGPU T arms); prod-res 4 H200, fresh ICs, swap decks (raydopp: rad_vet/verbose = 1), 30 cycles; steady s/cycle over cycles 2..29; device peak = Kokkos Cuda-space high water MiB/GPU',
     '| star | raydopp R1 / R2 s/cyc | raydopp peak | C (2282a8ac3) s/cyc mean / peak | T (r38) s/cyc mean / peak | raydopp/C s/cyc | raydopp/C peak | raydopp/T s/cyc | raydopp/T peak | rc/CW/FATAL R1 R2 |', '|' + '---|' * 10]
phys = []
for s in ('bsg', 'm35mms', 't9l62', 'm35zams'):
    Rr = [info(f'{S}/runs/{s}/{a}') for a in ('R1', 'R2')]; C = [info(f'{G}/t5/{s}/{a}') for a in ('1C', '2C')]; T = [info(f'{G}/t3/{s}/{a}') for a in ('2T', '3T')]
    mean = lambda L, k: St.mean([x[k] for x in L if x and x[k] == x[k]]) if any(L) else float('nan')
    rs, rp, cs, cp, ts, tp = mean(Rr, 'steady'), mean(Rr, 'peak'), mean(C, 'steady'), mean(C, 'peak'), mean(T, 'steady'), mean(T, 'peak')
    fl = ' '.join(f"{x['rc']}/{x['cw']}/{x['fatal']}" if x else '-' for x in Rr)
    o.append(f"| {s} | {' / '.join(f'{x[chr(115)+chr(116)+chr(101)+chr(97)+chr(100)+chr(121)]:.4f}' if x else '-' for x in Rr)} | {rp:.0f} | {cs:.4f} / {cp:.0f} | {ts:.4f} / {tp:.0f} | {rs/cs:.3f} | {rp/cp:.3f} | {rs/ts:.3f} | {rp/tp:.3f} | {fl} |")
    # physics vs 2282a8ac3 1C at the same cycles
    (ca, ra), (cc, rc_) = hst(f'{S}/runs/{s}/R1'), hst(f'{G}/t5/{s}/1C')
    p = [f'### {s}: physics, raydopp R1 vs 2282a8ac3 1C (same cycles)']
    if ra and rc_:
        n = min(len(ra), len(rc_)); i = n - 1
        lt = lambda cols, rows, k: rows[k][cols.index('L_top')]; et = lambda cols, rows, k: rows[k][cols.index('Etot')]
        p.append(f"- L_top at row {i} (t {ra[i][0]:.6e}): raydopp {lt(ca, ra, i):.6e}, C {lt(cc, rc_, i):.6e}, rel {(lt(ca, ra, i) - lt(cc, rc_, i))/lt(cc, rc_, i):+.3e}; max |rel| over rows 1..{i} {max(abs(lt(ca, ra, k) - lt(cc, rc_, k))/abs(lt(cc, rc_, k)) for k in range(1, n)):.3e}")
        p.append(f"- Etot drift (Etot(row {i}) - Etot(0))/Etot(0): raydopp {(et(ca, ra, i) - et(ca, ra, 0))/et(ca, ra, 0):+.3e}, C {(et(cc, rc_, i) - et(cc, rc_, 0))/et(cc, rc_, 0):+.3e}")
    rb = Rr[0]['bk'] if Rr[0] else {}
    refs = []
    if C[0] and C[0]['bk']: refs.append(('2282a8ac3 1C', C[0]['bk'], 29))
    if s == 'bsg':
        bb = info(f'{G}/books_2282'); refs.append(('2282a8ac3 verbose-1 run books_2282 (cycles <= 12)', bb['bk'] if bb else {}, 12))
        t3 = info(f'{G}/t3/bsg/1C'); refs.append(('ca15db31d (route 1, reverted) t3 1C', t3['bk'] if t3 else {}, 29))
    if s == 'm35zams' and not (C[0] and C[0]['bk']):
        t3 = info(f'{G}/t3/m35zams/1C'); refs.append(('ca15db31d (route 1, reverted) t3 1C; 2282a8ac3 m35zams arms ran without verbose (no books)', t3['bk'] if t3 else {}, 29))
    for lab, b, c1 in [('raydopp R1', rb, 29)] + refs:
        x = bkstat(b, 1, c1)
        p.append(f"- books {lab}, cycles 1..{c1}: " + (f"max |res_E| {x[0][0]:.2e}, max |res_p| r/th/phi {x[0][1]:.2e} / {x[0][2]:.2e} / {x[0][3]:.2e}; last (cycle {max(c for c in b if c <= c1)}) res_E {x[1][0]:.2e} res_p {x[1][1]:.2e} {x[1][2]:.2e} {x[1][3]:.2e}" if x else 'no books lines'))
    if s == 'bsg':
        x = bkstat(rb, 1, 12)
        if x: p.append(f"- books raydopp R1 cycles 1..12: max |res_E| {x[0][0]:.2e}, max |res_p| {x[0][1]:.2e} / {x[0][2]:.2e} / {x[0][3]:.2e}")
    phys += p
txt = '\n'.join(o + [''] + phys); open(S + '/rdtable.txt', 'w').write(txt + '\n'); print(txt)
