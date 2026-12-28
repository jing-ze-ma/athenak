"""pool.py: the runs of many tests at once on one machine (run_tests.py --pool).

serve(): each test is a process of its own and hands all its runs over at once; a run waits
in Slot() until this machine has room for it: a place on a card (at most `per` programs a
card) and a core for each rank.  The longest go first.  Tests come from a list or from a
queue file that several machines share.
Run: what Ctx.run returns there: the run's directory, which waits for the run when it is
used (os.path.join, open, '%s'); so a test's independent runs go side by side without a
word in the test, and a restart waits for the file it starts from.
"""
import fcntl
import json
import operator
import os
import select
import shutil
import signal
import socket
import subprocess
import sys
import tempfile
import threading
import time

import numpy as np


class Run(os.PathLike):
    """a run under way; its directory once it has ended (its error where it failed)"""

    def __init__(self, path, go):
        self.path, self.err, self.told = path, None, False
        self.t = threading.Thread(target=self.work, args=(go,), daemon=True)
        self.t.start()

    def work(self, go):
        try:
            go()
        except BaseException as e:
            self.err = e

    def wait(self):
        self.t.join()
        if self.err is not None and not self.told:
            self.told = True
            raise self.err
        return self.path

    __fspath__ = __str__ = wait

    def __format__(self, f):
        return format(self.wait(), f)

    def __add__(self, x):
        return self.wait() + x

    def __hash__(self):
        return hash(self.path)

    def __eq__(self, x):
        return self.path == (x.path if isinstance(x, Run) else x)


class Later:
    """a value still being worked out: the numbers of a run under way.  What is computed from
    it is one too (items, sums, methods); a test waits only where Python itself must know:
    float(), if, len(), open(), a numpy function.  settle() puts the values in their place."""

    def __init__(self, go, start=False):
        """start: work at once, in a thread; else when first asked for"""
        self._go, self._out, self._lock = go, None, threading.Lock()
        self._t = threading.Thread(target=self._work, daemon=True) if start else None
        if start:
            WORK.append(self)
            self._t.start()

    def _work(self):
        with self._lock:
            if self._out is None:
                try:
                    self._out = (self._go(), None)
                except BaseException as e:
                    self._out = (None, e)
                self._go = None

    def _get(self):
        self._work()
        if self._out[1] is not None:
            raise self._out[1]
        return self._out[0]

    def __getattr__(self, name):
        if name.startswith('_'):   # (what numpy, copy and pickle look for)
            raise AttributeError(name)
        return Later(lambda: getattr(self._get(), name))

    def __call__(self, *a, **k):
        return Later(lambda: self._get()(*settle(a), **settle(k)))

    def __setitem__(self, i, v):
        self._get()[i] = v

    def __array__(self, *a, **k):
        return np.asarray(self._get(), *a, **k)

    def __format__(self, f):
        return format(self._get(), f)

    __hash__ = None


def _late(name, f):
    setattr(Later, name, lambda self, *a: Later(lambda: f(self._get(), *settle(a))))


def _now(name, f):
    setattr(Later, name, lambda self, *a: f(self._get(), *settle(a)))


for _n in ('getitem', 'add', 'sub', 'mul', 'truediv', 'floordiv', 'mod', 'pow', 'neg', 'abs',
           'lt', 'le', 'gt', 'ge', 'eq', 'ne', 'and_', 'or_', 'invert'):
    _late('__%s__' % _n.strip('_'), getattr(operator, _n))
for _n in ('add', 'sub', 'mul', 'truediv', 'pow', 'and_', 'or_'):
    _late('__r%s__' % _n.strip('_'), lambda x, y, f=getattr(operator, _n): f(y, x))
for _n, _f in (('iter', iter), ('len', len), ('bool', bool), ('float', float), ('int', int),
               ('index', operator.index), ('str', str), ('repr', repr),
               ('contains', operator.contains), ('round', round)):
    _now('__%s__' % _n, _f)


WORK = []   # the Laters at work in this process (one test)


def later(go, n=0):
    """go() where runs are read as they end; with a pool a Later of it (n: a tuple of n)"""
    if 'VETT_POOL' not in os.environ:
        return go()
    x = Later(go, True)
    return tuple(x[i] for i in range(n)) if n else x


def settle(x):
    """x with every Later in it (also in dicts, lists, tuples) worked out"""
    if isinstance(x, Later):
        return settle(x._get())
    if isinstance(x, dict):
        return {k: settle(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return type(x)(settle(v) for v in x)
    return x


class Walls(dict):
    """run directory -> wall seconds: asking for one waits for its run"""

    def __getitem__(self, d):
        return dict.__getitem__(self, os.fspath(d))


class Slot:
    """with Slot(name, ranks) as env: room for one run, and the environment it gets"""

    def __init__(self, name, ranks, alone=False, key='', log=''):
        self.q = dict(name=name, ranks=ranks, alone=alone, key=key, log=log)

    def __enter__(self):
        self.s = socket.socket(socket.AF_UNIX)
        self.s.connect(os.environ['VETT_POOL'])
        self.s.sendall((json.dumps(self.q) + '\n').encode())
        return json.loads(self.s.makefile().readline())

    def __exit__(self, *a):
        self.s.close()


def chains(*logs):
    """from logs of serve(): {'test/run': seconds from the run's start to the end of its test
    had nothing waited for a place, 'test': the whole of it}.  A run follows the run of its
    test that ended last before it asked for its place."""
    runs, out = {}, {}
    rows = [q for f in logs if os.path.exists(f) for q in map(str.split, open(f))]
    for q in rows:
        if q[1] != '-':
            runs.setdefault(q[0].split('/')[0], []).append((q[0], *map(float, q[3:6])))
    for q in rows:
        if q[1] != '-':
            continue
        t, end = q[0], float(q[5])
        left, best = {}, 0.0   # time after a run's end, by the runs that follow it
        last = max((r[3] for r in runs.get(t, [])), default=float(q[3]))
        for n, ask, t0, t1 in sorted(runs.get(t, []), key=lambda r: -r[1]):
            c = t1 - t0 + (end - last if t1 == last else left.get(n, 0.0))
            out[n] = c
            before = [r for r in runs[t] if r[3] <= ask + 0.02]
            if before:
                b = max(before, key=lambda r: r[3])
                left[b[0]] = max(left.get(b[0], 0.0), ask - b[3] + c)
            else:
                best = max(best, ask - float(q[3]) + c)
        out[t] = max(best, out.get(t, 0.0)) or end - float(q[3])
    return out


def shared(*logs):
    """the runs that more than one test asked for, by the keys in logs of serve()"""
    who = {}
    for q in (q for f in logs if os.path.exists(f) for q in map(str.split, open(f))):
        if len(q) > 6:
            who.setdefault(q[6], set()).add(q[0].split('/')[0])
    return {k for k, t in who.items() if len(t) > 1}


class Tests:
    """the tests still to start: the names given, or the lines 'name seconds' of a file that
    other machines take from as well (path.taken: what was taken)"""

    def __init__(self, names, path):
        self.names, self.path = list(names), path

    def left(self):
        """is there one still to start?"""
        if not self.path:
            return bool(self.names)
        with open(self.path) as f:
            fcntl.lockf(f, fcntl.LOCK_SH)
            return any(r.split()[0] in self.names for r in f.read().splitlines())

    def take(self):
        if not self.path:
            return self.names.pop(0) if self.names else None
        with open(self.path, 'r+') as f:
            fcntl.lockf(f, fcntl.LOCK_EX)
            rows = f.read().splitlines()
            for i, r in enumerate(rows):
                n = r.split()[0]
                if n in self.names:
                    f.seek(0)
                    f.write(''.join(x + '\n' for x in rows[:i] + rows[i+1:]))
                    f.truncate()
                    with open(self.path + '.taken', 'a') as g:
                        g.write(n + '\n')
                    return n
        return None


class Others:
    """what the programs that are not this pool's take of its cores and cards: cores, by the
    CPU time they used since the last look (processes that may run on our cores), programs
    and free MiB of each card (nvidia-smi).  A process of its own looks every two seconds and
    writes a line to the pipe fd."""

    def __init__(self, cards, workdir):
        self.dir, self.cards = os.path.realpath(workdir), cards
        self.mine = os.sched_getaffinity(0)
        self.ticks, self.t, self.master = {}, 0.0, os.getpid()
        self.cores, self.prog, self.free = 0.0, {}, {}
        self.look()
        self.fd, w = os.pipe()
        master = os.getpid()
        if os.fork() == 0:
            time.sleep(0.5)
            while os.getppid() == master:
                self.look()
                os.write(w, (json.dumps([self.cores, self.prog, self.free]) + '\n').encode())
                time.sleep(2.0)
            os._exit(0)
        os.close(w)
        self.read()

    def read(self):
        self.cores, *q = json.loads(os.read(self.fd, 1 << 16).splitlines()[-1])
        self.prog, self.free = [{int(k): v for k, v in x.items()} for x in q]

    def ours(self, pid):
        """a test's process, or a run in the work directory"""
        try:
            stat = open('/proc/%d/stat' % pid).read().rsplit(')', 1)[1].split()
            return self.master in (pid, int(stat[1])) or os.readlink(
                '/proc/%d/cwd' % pid).startswith(self.dir)
        except OSError:
            return True   # (gone, or somebody else's: not on our cores)

    def look(self):
        now, new, used = time.time(), {}, 0.0
        for p in filter(str.isdigit, os.listdir('/proc')):
            try:
                if os.stat('/proc/' + p).st_uid != os.getuid():
                    continue
                q = open('/proc/%s/stat' % p).read().rsplit(')', 1)[1].split()
                new[p] = int(q[11]) + int(q[12])
                d = new[p] - self.ticks.get(p, new[p] if not self.t else 0)
                if d > 0 and not self.ours(int(p)) and os.sched_getaffinity(
                        int(p)) <= self.mine:
                    used += d
            except (OSError, IndexError):
                pass
        dt = max(now - self.t, 0.1)
        # (at once up, slowly down: a program between two starts keeps its core)
        self.cores = max(used/os.sysconf('SC_CLK_TCK')/dt, 0.7*self.cores)
        self.ticks, self.t = new, now
        if self.cards:
            self.smi()

    def smi(self):
        def ask(what):
            t = subprocess.run(['nvidia-smi', '--query-' + what, '--format=csv,noheader,'
                                'nounits'], capture_output=True, text=True).stdout
            return [[x.strip() for x in q.split(',')] for q in t.splitlines()]
        try:
            g = {q[1]: (int(q[0]), int(q[2])) for q in ask('gpu=index,uuid,memory.free')}
            n = dict.fromkeys(self.cards, 0)
            for u, pid, name in ask('compute-apps=gpu_uuid,pid,process_name'):
                if u in g and 'mps' not in name and not self.ours(int(pid)):
                    n[g[u][0]] = n.get(g[u][0], 0) + 1
            self.free, self.prog = dict(g.values()), n
        except (OSError, ValueError, IndexError):
            pass   # (no answer: the last one stands)


def mpi(ranks, tmp):
    """the MPI library's settings for a run on one machine: no search for network cards, no
    helper program beside a single rank (the same bits, a start in half the time).  tmp: a
    folder of the run's own for the library's files: single ranks without the helper all
    take the same names, and the first to end would remove them under the others"""
    os.makedirs(tmp, exist_ok=True)
    e = {'coll_hcoll_enable': '0', 'pml': 'ob1',
         'btl': 'self' + (',vader,smcuda' if ranks > 1 else '')}
    if ranks == 1:
        e.update(ess_singleton_isolated='1', orte_tmpdir_base=tmp)
    return {k: v for k, v in (('OMPI_MCA_' + k, v) for k, v in e.items())
            if k not in os.environ}


def taken(locks):
    """does somebody hold one of these lock files alone (a timing on this machine)?"""
    for p in locks:
        try:
            with open(p) as f:
                fcntl.flock(f, fcntl.LOCK_SH | fcntl.LOCK_NB)
        except BlockingIOError:
            return True
        except OSError:
            pass
    return False


class Doors:
    """the cards a pool may use now.  locks: files, or CARD=FILE.  A card with a file joins when
    nobody holds that file alone (a timing on it); the pool then shares the file with other
    pools until it ends.  The other cards do not wait for it.  A file without a card: nothing
    starts while it is held alone."""

    def __init__(self, cards, locks):
        self.all = [x for x in locks if '=' not in x]
        self.of = {int(x.split('=', 1)[0]): x.split('=', 1)[1] for x in locks if '=' in x}
        self.cards, self.held, self.t, self.quiet = list(cards), [], 0.0, False
        self.open = [c for c in cards if c not in self.of]
        self.look()

    def look(self):
        """every 5 s, True then: who may join"""
        if time.time() - self.t < 5:
            return False
        self.t, self.quiet = time.time(), taken(self.all)
        for c in [c for c in self.cards if c not in self.open]:
            f = open(self.of[c], 'a')
            try:
                fcntl.flock(f, fcntl.LOCK_SH | fcntl.LOCK_NB)
            except BlockingIOError:
                f.close()
                continue
            self.held.append(f)   # (the lock lasts as long as the file is open)
            self.open.append(c)
            print('card %d joins at %s' % (c, time.strftime('%H:%M:%S')), flush=True)
        return True


def started(q):
    """has the run done its set-up (its first cycle is told in its log)?"""
    try:
        with open(q['log'], 'rb') as f:
            return b'elapsed=' in f.read(1 << 20)
    except OSError:
        return False


ROOM = 3000   # MiB that must be free on a card for one more program


def serve(tests, work, tell, cards=(), per=4, cores=8, rank_cores=1, walls=None,
          log=None, workdir='.', common=(), starts=0, locks=()):
    """start tests while there is room, give their runs places; work(name) runs one test in
    a process of its own and returns its row, tell(row) gets it.  A start waits while this
    pool's programs and the others' together would fill the cores (90 %) or a card.  log: a
    file for a line a run, 'name ranks card asked started ended key' (key: the same for the
    same run in two tests), and one a test, 'name - - started - ended'.  common: the keys
    of runs that several tests ask for: made once, copied for the others.  starts: at most
    so many runs at once before their first cycle (0: no limit; programs that start on a
    machine wait for each other in the cards' driver).  locks: see Doors.
    SIGTERM to the process in WORKDIR/pool.pid ends all."""
    others, size = Others(cards, workdir), 0.9*len(os.sched_getaffinity(0))
    door, most = Doors(cards, locks), cores
    cores = max(1, most*len(door.open)//len(cards)) if cards else cores
    walls, log = walls or {}, log or open(os.devnull, 'w')
    busy = {c: 0 for c in cards}
    tmp = tempfile.mkdtemp(prefix='vpool')
    path = os.path.join(tmp, 's')
    srv = socket.socket(socket.AF_UNIX)
    srv.bind(path)
    srv.listen(1024)
    os.environ['VETT_POOL'] = path
    kids, wait, run, more, last = {}, [], {}, True, 0.0   # fd -> ..
    seen = {}   # a test's process -> when it began or last had a run
    runs_n = [0]
    young = []   # runs before their first cycle
    with open(os.path.join(workdir, 'pool.pid'), 'w') as f:
        f.write('%d\n' % os.getpid())

    def stop(*_):
        for sig in (signal.SIGTERM, signal.SIGKILL):
            for k in kids.values():   # (a test and its runs: a group of their own)
                try:
                    os.killpg(k['pid'], sig)
                except OSError:
                    pass
            for p in filter(str.isdigit, os.listdir('/proc')):   # (what mpirun left)
                try:
                    if sig == signal.SIGKILL and os.readlink('/proc/%s/cwd' % p).startswith(
                            others.dir + '/'):
                        os.kill(int(p), sig)
                except OSError:
                    pass
            time.sleep(4.0 if sig == signal.SIGTERM else 0.5)
        shutil.rmtree(tmp, ignore_errors=True)
        print('STOPPED: %d tests under way ended' % len(kids), flush=True)
        os._exit(1)
    signal.signal(signal.SIGTERM, stop)

    def used():
        return sum(rank_cores*q['ranks'] for q in run.values())

    def own():
        runs_n[0] += 1
        return os.path.join(tmp, str(runs_n[0]))

    def store(q):
        return os.path.join(os.path.abspath(workdir), 'common', q['key'])

    def full(c):
        return busy[c] + others.prog.get(c, 0)

    def place(q, held):
        """the environment of a run that fits now, or None.  held: the cards kept free for
        a run of several ranks that waits; one that does not fit takes the emptiest"""
        n = used() + rank_cores*q['ranks']
        if n > cores and run or n + others.cores > size and (run or others.cores > size/2):
            return None
        if not cards:
            return mpi(q['ranks'], own())
        if starts and len(young) >= starts or door.quiet:
            return None
        n = per if q['alone'] else min(q['ranks'], per)
        fits = [c for c in door.open if c not in held and others.free.get(c, ROOM) >= ROOM and (
            full(c) + n <= per or not busy[c] and time.time() - q['ask'] > 60)]
        if not fits:
            if n > 1 and not held and (len(door.open) > 1 or time.time() - q['ask'] > 20):
                held.append(min(door.open, key=lambda c: (others.prog.get(c, 0), busy[c])))
            return None
        g = min(fits, key=full)
        busy[g] += n
        q['on'] = (g, n)
        young.append(q)
        return dict(mpi(q['ranks'], own()), CUDA_VISIBLE_DEVICES=str(g), RG_GPU=str(g))

    while more or kids:
        held = []
        young[:] = [q for q in young if q['s'].fileno() in run and not started(q)]
        if door.look() and cards:   # (a closed card keeps its share of the cores)
            cores = max(1, most*len(door.open)//len(cards))
            if more and not kids and not door.open:
                more = tests.left()   # (other machines may end the list meanwhile)
        making = {q['key'] for q in run.values() if 'keep' in q}
        for q in [q for q in wait if q['key'] in common and q['key'] not in making]:
            if os.path.exists(store(q)):
                wait.remove(q)
                q['s'].sendall((json.dumps({'same': store(q)}) + '\n').encode())
                q['t'] = seen[q['pid']] = time.time()
                run[q['s'].fileno()] = dict(q, ranks=0)
        wait.sort(key=lambda q: -walls.get(q['name'], walls.get(q['name'].split('/')[0],
                                                                1e9)))
        for q in list(wait):
            env = None if q['key'] in making else place(q, held)
            if env is not None:
                if q['key'] in common:
                    env['keep'] = q['keep'] = store(q)
                    making.add(q['key'])
                wait.remove(q)
                run[q['s'].fileno()] = q
                q['t'] = seen[q['pid']] = time.time()
                q['s'].sendall((json.dumps(env) + '\n').encode())
        # a test without a run is at its python part: one core; it will want a place
        # if it has just begun or just had a run
        act = {q['pid'] for q in list(run.values()) + wait}
        idle = [k['pid'] for k in kids.values() if k['pid'] not in act]
        soon = sum(1 for p in idle if time.time() - seen[p] < 3)
        room = min(cores, size - others.cores) - used() - len(idle)
        if cards:
            room = min(room, sum(max(0, per - full(c)) for c in door.open if c not in held)
                       - soon)
        # (none while a run of one rank waits: it found no core or no memory, nor would the
        # next one, and a test taken here is lost to the other machines)
        stuck = any(q['ranks'] == 1 and q['key'] not in making for q in wait)
        if (more and room >= rank_cores and not stuck and not door.quiet and
                time.time() - last > 0.05):
            name = tests.take()
            more = name is not None
            if more:
                r, w = os.pipe()
                sys.stdout.flush()
                pid = os.fork()
                if pid == 0:
                    try:
                        signal.signal(signal.SIGTERM, signal.SIG_DFL)
                        os.setpgid(0, 0)
                        os.close(r)
                        with os.fdopen(w, 'w') as f:
                            f.write(json.dumps(work(name), default=lambda x: x.item()
                                               if hasattr(x, 'item') else str(x)))
                    finally:
                        os._exit(0)
                os.close(w)
                kids[r] = dict(pid=pid, name=name, t=time.time(), txt=b'')
                last = seen[pid] = time.time()
                continue
        for fd in select.select([srv, others.fd] + list(kids) + list(run), [], [], 0.05 if more
                                else 0.2 if young and wait else 1.0)[0]:
            if fd == others.fd:
                others.read()
            elif fd is srv:
                s = srv.accept()[0]
                q = json.loads(s.makefile().readline())
                pid = s.getsockopt(socket.SOL_SOCKET, socket.SO_PEERCRED, 12)
                wait.append(dict(q, s=s, ask=time.time(),
                                 pid=int.from_bytes(pid[:4], sys.byteorder)))
            elif fd in run:   # (its end: the test closed the connection)
                q = run.pop(fd)
                seen[q['pid']] = time.time()
                if 'on' in q:
                    busy[q['on'][0]] -= q['on'][1]
                q['s'].close()
                print(q['name'], q['ranks'], q.get('on', '-')[0], '%.1f %.1f %.1f' % (
                    q['ask'], q['t'], time.time()), q['key'], file=log, flush=True)
            elif fd in kids:
                b = os.read(fd, 1 << 16)
                kids[fd]['txt'] += b
                if not b:
                    k = kids.pop(fd)
                    os.close(fd)
                    os.waitpid(k['pid'], 0)
                    print(k['name'], '- - %.1f - %.1f' % (k['t'], time.time()), file=log,
                          flush=True)
                    tell(json.loads(k['txt']) if k['txt'] else
                         [k['name'], {}, ['ERROR the test process died'],
                          time.time() - k['t']])
    srv.close()
    shutil.rmtree(tmp, ignore_errors=True)
