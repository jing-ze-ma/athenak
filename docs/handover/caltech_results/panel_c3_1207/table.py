# table.py: per-run panel numbers from log, user.hst, smi.txt (run inside the holder via srun --overlap)
import glob, os, re, sys
X = '/resnick/groups/carnegie_poc/jingze/panel_c3_1207'
def hst(path):
    cols, rows = None, []
    for l in open(path):
        if l.startswith('#') and '[1]=' in l:
            cols = [c.split('=')[1] for c in l[1:].split()]
        elif not l.startswith('#') and l.strip():
            rows.append([float(x) for x in l.split()])
    return cols, rows
for bn in ('athena', ):
    pass
out = []
for d in sorted(glob.glob(X + '/*/*/*')):
    if not os.path.isfile(d + '/log'): continue
    b, s, a = d.split('/')[-3:]
    log = open(d + '/log', errors='replace').read()
    el = re.findall(r'^elapsed=(\S+) cycle=(\d+) time=(\S+) dt=(\S+)', log, re.M)
    rl = open(d + '/run.log').read()
    rc = re.search(r'rc=(\d+)', rl); end = re.search(r'end: (Terminating on [a-z ]+)', rl)
    cw = log.count('CLEAN WARNING'); fat = log.count('### FATAL')
    rt = re.search(r'dt_retry: .*?(\d+) retries', log)
    fl = re.search(r'### FATAL[^\n]*\n([^\n]*)', log)
    pk = {}
    for l in open(d + '/smi.txt'):
        p = l.replace(' ', '').split(',')
        if len(p) == 2 and p[1].strip().isdigit(): pk[p[0]] = max(pk.get(p[0], 0), int(p[1]))
    r = dict(b=b, s=s, a=a, rc=rc.group(1) if rc else '?', end=end.group(1) if end else 'none',
             cw=cw, fatal=fat, retries=rt.group(1) if rt else '?', peak=max(pk.values()) if pk else 0,
             peaks='/'.join(str(pk[k]) for k in sorted(pk)), fmsg=fl.group(1)[:200] if fl else '')
    c1 = [e for e in el if e[1] == '1']
    if c1 and el:
        e1, t1 = float(c1[0][0]), float(c1[0][2]); ee, ne, te, dte = float(el[-1][0]), int(el[-1][1]), float(el[-1][2]), float(el[-1][3])
        r.update(cyc=ne, t=te, wall_day=(ee - e1)/(te - t1)*86400 if te > t1 else 0, spc=(ee - e1)/max(ne - 1, 1), dt=dte, e1=e1)
    h = glob.glob(d + '/*.user.hst')
    if h:
        cols, rows = hst(h[0])
        if rows and 'L_top' in cols and 'Etot' in cols and 'L_in' in cols:
            it, iL, iT, iE = cols.index('time'), cols.index('L_in'), cols.index('L_top'), cols.index('Etot')
            r['Ltop'] = rows[-1][iT]; r['Lin'] = rows[-1][iL]
            flux = sum(0.5*(rows[k][iL] - rows[k][iT] + rows[k-1][iL] - rows[k-1][iT])*(rows[k][it] - rows[k-1][it]) for k in range(1, len(rows)))
            gin = sum(0.5*(rows[k][iL] + rows[k-1][iL])*(rows[k][it] - rows[k-1][it]) for k in range(1, len(rows)))
            r['Ebook'] = ((rows[-1][iE] - rows[0][iE]) - flux)/gin if gin else 0
    out.append(r)
for r in out:
    print(' | '.join(f'{k}={v:.4g}' if isinstance(v, float) else f'{k}={v}' for k, v in r.items()))
