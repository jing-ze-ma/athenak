# ana.py SQLITE NCYC C_FIRST C_LAST: count NewTimeStep clusters, infer clusters per cycle, run gaps.py (and syncattr.py) on cycles C_FIRST..C_LAST
import sys, os, subprocess, sqlite3
db, ncyc, cf, cl = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
T = os.path.dirname(os.path.abspath(__file__))
c = sqlite3.connect(db).cursor(); S = dict(c.execute('select id,value from StringIds'))
mk = sorted(st for st, dn in c.execute('select start,demangledName from CUPTI_ACTIVITY_KIND_KERNEL') if 'NewTimeStep' in S.get(dn, ''))
cl_ = []
for t in mk:
    if not cl_ or t - cl_[-1][-1] > 2e8: cl_.append([t])
    else: cl_[-1].append(t)
n = len(cl_); sub = max(1, round(n / (ncyc + 1)))
print(f'# {db}: {len(mk)} NewTimeStep kernels in {n} clusters over {ncyc} cycles -> {sub} cluster(s) per cycle; window cycles {cf}..{cl} = clusters {cf*sub}..{(cl+1)*sub}')
sys.stdout.flush()
subprocess.run([sys.executable, T + '/gaps.py', db, str(cf * sub), str((cl - cf + 1) * sub), str(sub)])
tabs = {r[0] for r in c.execute("select name from sqlite_master where type='table'")}
if 'NVTX_EVENTS' in tabs and c.execute('select count(*) from NVTX_EVENTS where eventType=59').fetchone()[0] > 0:
    print('# syncattr.py'); sys.stdout.flush()
    subprocess.run([sys.executable, T + '/syncattr.py', db, str(cf * sub), str((cl - cf + 1) * sub), str(sub), '30'])
else: print('# syncattr.py skipped: no NVTX push/pop ranges (Kokkos labels) in this report')
mp = [t for t in tabs if t.startswith('MPI_') and t.endswith('EVENTS')]
if mp:
    w0, w1 = cl_[cf * sub][0], cl_[min((cl + 1) * sub, n - 1)][0]; tot = 0
    for t in mp:
        try: tot += sum(min(en, w1) - max(st, w0) for st, en in c.execute(f'select start,end from {t} where end>? and start<?', (w0, w1)))
        except Exception: pass
    print(f'# MPI time in the window: {tot/1e6/(cl - cf + 1):.1f} ms per cycle (tables {sorted(mp)})')
else: print('# no MPI tables in this report')
