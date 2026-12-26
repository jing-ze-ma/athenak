#!/usr/bin/env python3
"""slurm_suite.py: the clean VET suite with every test its own Slurm job.

usage: slurm_suite.py submit --exe PATH [--star-exe PATH] --workdir DIR [--only A,B]
                             [--quick] [--partition P] [--sbatch 'extra args']
                             [--prelude 'module load ...'] [--keys '...'] [--keep]
       slurm_suite.py status --workdir DIR [--update-sizes]

submit: one sbatch per test (run_tests.py --only NAME --jobs 1), sized from
ref/test_sizes.json: -c = the test's peak busy cores (ranks x threads of the runs it has
going at the same time, measured), -t = 3 x its measured wall + 5 min (at least 15 min).
Tests without a measured size get -c 16 -t 2 h.  The longest tests are submitted first.
status: PASS / FAIL / state of every test, the slow ones (> 20 min) marked;
--update-sizes rewrites ref/test_sizes.json from this run's measurements (wall from the
test's record, peak cores from the run log VETT_RUNLOG of vett.run, memory from sacct).
"""  # noqa: E501
import argparse
import json
import math
import os
import re
import shlex
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SIZES = os.path.join(HERE, 'ref', 'test_sizes.json')
SLOW = 1200.0


def test_names(quick, only):
    sys.path.insert(0, HERE)
    import run_tests  # noqa: E402 (the TESTS list; imports numpy)
    return [n for n, _, q in run_tests.TESTS if (not quick or q) and
            (not only or n in only.split(','))]


def sizes():
    return json.load(open(SIZES)) if os.path.exists(SIZES) else {}


def submit(a):
    w = os.path.abspath(a.workdir)
    for s in ('logs', 'res', 'runlog', 'runs'):
        os.makedirs(os.path.join(w, s), exist_ok=True)
    sz = sizes()
    names = sorted(test_names(a.quick, a.only),
                   key=lambda n: -sz.get(n, {}).get('wall', 1e9))
    rt = os.path.join(HERE, 'run_tests.py')
    jobs = []
    for n in names:
        s = sz.get(n, {})
        cpus = max(a.threads, int(s.get('cpus', a.default_cpus)))
        wall = float(s.get('wall', a.default_wall))
        tmin = max(15, int(math.ceil((3*wall + 300)/60)))
        mem = int(s.get('mem_gb', 0)) or 2*cpus
        cmd = [sys.executable, rt, '--only', n, '--jobs', '1', '--threads',
               str(a.threads), '--exe', os.path.abspath(a.exe), '--mpirun', a.mpirun,
               '--workdir', os.path.join(w, 'runs', n),   # (own mpi_check dir)
               '--record', os.path.join(w, 'res', n + '.json')]
        if a.star_exe:
            cmd += ['--star-exe', os.path.abspath(a.star_exe)]
        if a.keys:
            cmd += ['--keys', a.keys]
        if a.keep:
            cmd += ['--keep']
        sh = '%s export VETT_RUNLOG=%s OMP_PROC_BIND=false OPENBLAS_NUM_THREADS=1; ' \
             'rm -f $VETT_RUNLOG; %s' % (a.prelude + ';' if a.prelude else '',
                                          os.path.join(w, 'runlog', n + '.log'),
                                          ' '.join(shlex.quote(x) for x in cmd))
        sb = ['sbatch', '--parsable', '-J', 'vt_' + n, '-N1', '-n1', '-c', str(cpus),
              '--mem=%dG' % mem, '-t', str(tmin),
              '-o', os.path.join(w, 'logs', n + '.%j.out')]
        if a.partition:
            sb += ['-p', a.partition]
        sb += shlex.split(a.sbatch) + ['--wrap', sh]
        if a.dry:
            print(' '.join(shlex.quote(x) for x in sb))
            continue
        jid = subprocess.check_output(sb, text=True).strip().split(';')[0]
        jobs.append((n, jid, cpus, tmin))
        print('%-24s %s  -c %2d -t %4d min' % (n, jid, cpus, tmin), flush=True)
    if jobs:
        with open(os.path.join(w, 'jobs.txt'), 'a') as f:
            for j in jobs:
                f.write('%s %s %d %d\n' % j)
        print('%d tests submitted; jobs in %s/jobs.txt' % (len(jobs), w))


def peak_cores(path):
    """the most cores the runs of a test kept busy at once (sum of ranks x threads over
    the runs that overlap in time)."""
    ev = []
    for ln in open(path):
        t0, t1, r, t = ln.split()[:4]
        ev += [(float(t0), int(r)*int(t)), (float(t1), -int(r)*int(t))]
    cur = best = 0
    for _, d in sorted(ev, key=lambda e: (e[0], e[1])):
        cur += d
        best = max(best, cur)
    return best


def sacct(jid):
    out = subprocess.run(['sacct', '-j', jid, '-n', '-P', '-o',
                          'JobName,State,ElapsedRaw,MaxRSS'], text=True,
                         capture_output=True).stdout.split('\n')
    st, el, rss = '?', 0, 0.0
    for ln in out:
        f = ln.split('|')
        if len(f) < 4:
            continue
        if not f[0].startswith(('batch', 'extern')) and st == '?':
            st, el = f[1].split()[0], int(f[2] or 0)
        m = re.match(r'([\d.]+)([KMG]?)', f[3])
        if m:
            rss = max(rss, float(m.group(1))*{'K': 1e-6, 'M': 1e-3, 'G': 1,
                                              '': 1e-9}[m.group(2)])
    return st, el, rss


def status(a):
    w = os.path.abspath(a.workdir)
    last = {}
    for ln in open(os.path.join(w, 'jobs.txt')):
        n, jid, cpus, tmin = ln.split()
        last[n] = (jid, int(cpus), int(tmin))   # (a resubmit replaces the earlier job)
    sz, rows, npass, npart, nfail, nwait = sizes(), [], 0, 0, 0, 0
    for n, (jid, cpus, tmin) in last.items():
        st, el, rss = sacct(jid)
        res = os.path.join(w, 'res', n + '.json')
        line = ''
        for lg in sorted(os.listdir(os.path.join(w, 'logs'))):
            if lg.startswith(n + '.' + jid + '.'):
                for x in open(os.path.join(w, 'logs', lg), errors='replace'):
                    if re.match(r'^(PASS|KNOWN|PART|FAIL|SKIP) ', x):
                        line = x.strip()
        if line.startswith('PASS'):
            v = 'PASS'
            npass += 1
        elif line.startswith(('KNOWN', 'PART')):   # (a known limit; a part left out)
            v = line.split()[0]
            npart += 1
        elif line.startswith('SKIP'):
            v = 'SKIP'
        elif line.startswith('FAIL'):
            v = 'FAIL'
            nfail += 1
        elif st not in ('PENDING', 'RUNNING', 'REQUEUED', 'REQUEUE_HOLD'):
            v = st   # (no verdict: preempted, timeout, cancelled, node fail)
            nfail += 1
        else:
            v = st
            nwait += 1
        wall = None
        if os.path.exists(res):
            wall = json.load(open(res)).get(n, {}).get('wall')
        rl = os.path.join(w, 'runlog', n + '.log')
        pk = peak_cores(rl) if os.path.exists(rl) else None
        rows.append((n, jid, v, el, cpus, pk, rss, line))
        if a.update_sizes and wall is not None and pk:
            sz[n] = dict(wall=round(wall), cpus=int(pk),
                         mem_gb=max(4, int(math.ceil(1.5*rss))))
    for n, jid, v, el, cpus, pk, rss, line in sorted(rows, key=lambda r: -r[3]):
        print('%-7s %-24s %8s %6d s %s -c %2d peak %s  %.1f GB  %s' % (
            v, n, jid, el, 'SLOW' if el > SLOW else '    ', cpus, pk, rss,
            line[:160] if v != 'PASS' else ''))
    redo = [r[0] for r in rows if r[2] not in ('PASS', 'KNOWN', 'PART', 'FAIL', 'SKIP',
                                             'PENDING', 'RUNNING')]
    if redo:   # (preempted, timed out, node failure: no verdict; submit them again)
        print('no verdict (resubmit with submit --only): %s' % ','.join(sorted(redo)))
    print('%d passed, %d known or in part, %d failed, %d pending/running, of %d; longest %d s' % (
        npass, npart, nfail, nwait, len(rows), max([r[3] for r in rows] or [0])))
    if a.update_sizes:
        json.dump(dict(sorted(sz.items())), open(SIZES, 'w'), indent=1)
        print('sizes written to', SIZES)
    sys.exit(1 if nfail else (2 if nwait else 0))


def main():
    p = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    sp = p.add_subparsers(dest='cmd', required=True)
    s = sp.add_parser('submit')
    s.add_argument('--exe', required=True)
    s.add_argument('--star-exe', default='')
    s.add_argument('--workdir', required=True)
    s.add_argument('--only', default='')
    s.add_argument('--quick', action='store_true')
    s.add_argument('--threads', type=int, default=4)
    s.add_argument('--partition', default='')
    s.add_argument('--sbatch', default='', help='extra sbatch arguments')
    s.add_argument('--prelude', default='', help='shell commands before the test')
    s.add_argument('--mpirun', default='mpirun --oversubscribe --bind-to none')
    s.add_argument('--keys', default='')
    s.add_argument('--keep', action='store_true')
    s.add_argument('--default-cpus', type=int, default=16)
    s.add_argument('--default-wall', type=float, default=2400.0)
    s.add_argument('--dry', action='store_true', help='print the sbatch lines only')
    t = sp.add_parser('status')
    t.add_argument('--workdir', required=True)
    t.add_argument('--update-sizes', action='store_true')
    a = p.parse_args()
    submit(a) if a.cmd == 'submit' else status(a)


if __name__ == '__main__':
    main()
