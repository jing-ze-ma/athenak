# h200table.py (TASK 08s): Pass A table + Pass B kernel-timer top-20 / labels / arm2-arm1 delta; writes text files to OUT (no commit)
import glob, os, re, sys
X = '/resnick/groups/carnegie_poc/jingze/cprod_1208/h200slow'
OUT = '/resnick/groups/carnegie_poc/jingze/wt_bsgnote1101/docs/handover/caltech_results/H200SLOW_1208'
os.makedirs(OUT, exist_ok=True)
ARM = {1: 'C3 9c640f52d LB0', 2: 'C4.4 b104adbfb LB2', 3: 'C4.4 LB2 + hrflux_pass_contract=false', 4: 'C4.4 LB2 + time/dt_retry=false',
       5: 'C4.1 49ee89997 LB0', 6: 'C4.2.1 ab53033cd LB0', 7: 'C4.4-nospeedc 81ba536dd LB2 (DIAG)', 8: 'CPROD 10602d5d2 LB2'}
LAB = ['vet_vgd_shell_int', 'vet_vgd_shell_edge', 'vet_vgd_shell_xff', 'vet_vgd_shell_bin', 'vcap', 'vcap_xi', 'hydro_am_bflx', 'dfl_f1', 'dfl_f2', 'dfl_f3', 'cln_clositer', 'dtr:', 'dtrh:']
def passA(a):
    d = f'{X}/A/arm{a}'
    if not os.path.isfile(d + '/log'): return None
    log = open(d + '/log', errors='replace').read(); rl = open(d + '/run.log').read()
    el = {int(c): float(e) for e, c in re.findall(r'^elapsed=(\S+) cycle=(\d+)', log, re.M)}
    r = {'md5': re.search(r'BIN (\w{8})', rl).group(1), 'rc': (re.search(r'rc=(\d+)', rl) or [0, '?'])[1] if re.search(r'rc=(\d+)', rl) else '?'}
    ks = sorted(el); r['main'] = el[ks[-1]] - el[ks[0]] if ks else float('nan')
    r['spc'] = (el[6006] - el[5991])/15 if 6006 in el and 5991 in el else float('nan')
    r['cw'] = log.count('CLEAN WARNING'); r['fatal'] = log.count('### FATAL')
    r['dtr'] = len(re.findall(r'DT_RETRY', log)); r['vceil'] = len(re.findall(r'vceil_phi cycle', log)); r['redo'] = len(re.findall(r'ClosureRedo|redo', log))
    it = sm = 0
    for c, i, s in re.findall(r'^CLEAN cycle (\d+) t2s \d+ it (\d+) \(sum (\d+)\)', log, re.M):
        if 5991 <= int(c) <= 6006: it += int(i); sm += int(s)
    r['it'], r['sum'] = it, sm
    u = glob.glob(d + '/*.user.hst'); pic = []
    if u:
        for l in open(u[0]):
            if not l.startswith('#') and l.strip(): pic.append(float(l.split()[21]))
    r['picard'] = sum(pic)/len(pic) if pic else float('nan')
    return r
def kp(a):
    # this kokkos-tools version (20240906) prints the kp_reader-format summary to rank 0's stdout at finalize (no .dat): parse it from the log
    f = f'{X}/B/arm{a}/log'
    if not os.path.isfile(f): return None
    L = open(f, errors='replace').read().splitlines(); K = {}; sec = None
    for i, l in enumerate(L):
        if l.startswith('Regions'): sec = 'R'
        elif l.startswith('Kernels'): sec = 'K'
        elif l.startswith('Summary'): sec = None
        elif l.startswith('- ') and sec and i + 1 < len(L):
            p = L[i + 1].split()
            try: K[(sec, l[2:].strip())] = dict(typ=p[0], tot=float(p[1]), calls=int(p[2]), per=float(p[3]))
            except Exception: pass
    return K
o = []
o.append('# Pass A: t9l62 rst cycle 5986 -> 6006, 4 H200, prod srun/modules, no tool')
o.append('| arm | binary | md5 | rc | main s | s/cycle 5991-6006 | ratio vs arm 1 | CW | FATAL | DT_RETRY lines | Picard mean (user col 22) | vceil_phi cycle lines | ClosureRedo/redo lines | CLEAN it sum / (sum) sum, 5991-6006 |')
o.append('|' + '---|' * 14)
A = {a: passA(a) for a in ARM}
for a in ARM:
    r = A[a]
    if not r: o.append(f'| {a} | {ARM[a]} | missing |'); continue
    rat = r['spc']/A[1]['spc'] if A.get(1) else float('nan')
    o.append(f"| {a} | {ARM[a]} | {r['md5']} | {r['rc']} | {r['main']:.1f} | {r['spc']:.4f} | {rat:.3f} | {r['cw']} | {r['fatal']} | {r['dtr']} | {r['picard']:.4g} | {r['vceil']} | {r['redo']} | {r['it']} / {r['sum']} |")
P = {a: kp(a) for a in ARM}
for a in ARM:
    K = P[a]
    if not K: continue
    o.append(f'\n# Pass B arm {a} ({ARM[a]}): kernel timer, rank 0; top 20 by total time (kernels and regions)')
    o.append('| kind | name | type | calls | total s | s/call |'); o.append('|---|---|---|---|---|---|')
    for (sec, n), v in sorted(K.items(), key=lambda kv: -kv[1]['tot'])[:20]:
        o.append(f"| {sec} | {n[:120]} | {v['typ']} | {v['calls']} | {v['tot']:.4f} | {v['per']:.3e} |")
    o.append(f'labelled kernels/regions in arm {a}:')
    for lab in LAB:
        hits = [(k, v) for k, v in K.items() if lab in k[1]]
        o.append(f"  {lab}: " + ('; '.join(f"{k[1][:80]} calls {v['calls']} total {v['tot']:.4f} s" for k, v in sorted(hits, key=lambda kv: -kv[1]['tot'])[:6]) if hits else 'not present'))
if P.get(1) and P.get(2):
    o.append('\n# arm 2 minus arm 1 (kernels+regions by name): 10 largest increases of total s')
    o.append('| name | arm1 total s (calls) | arm2 total s (calls) | delta s |'); o.append('|---|---|---|---|')
    keys = set(P[1]) | set(P[2])
    dl = sorted(((k, P[2].get(k, {}).get('tot', 0) - P[1].get(k, {}).get('tot', 0)) for k in keys), key=lambda x: -x[1])[:10]
    for k, dd in dl:
        g = lambda a: f"{P[a][k]['tot']:.4f} ({P[a][k]['calls']})" if k in P[a] else '-'
        o.append(f'| {k[0]}: {k[1][:110]} | {g(1)} | {g(2)} | {dd:+.4f} |')
txt = '\n'.join(o)
open(OUT + '/H200SLOW_tables.md', 'w').write(txt + '\n'); print(txt)
