"""vett.py: small helpers for the clean VET test suite (Python standard library + numpy).

- read_bin(path): an AthenaK .bin dump as {variable: global array (nx3, nx2, nx1)} plus
  'time' and 'cycle' (single-level meshes; MeshBlocks placed by their logical location;
  cubed sphere: its six panels one after another along x3); on a stretched radial grid
  also '_x1v', the cells' radii (cell_centres is for uniform meshes only).  A layered
  mesh (<mesh>/layer_f): the global arrays on the finest lateral grid (a coarse row's
  cells repeated over their children; x1: the rows' cells one after another) and
  '_rows', per MeshBlock x1 row {'f': lateral factor, 'i0': first x1 cell, variable:
  its own (nx3/f, nx2/f, n1) array}.
- read_blocks(path): the same dump as a list of (extent, {variable: (n3, n2, n1)}) per
  MeshBlock in file (gid) order (the cubed sphere: one panel after another).
- read_hst(path): a .hst file as (labels, 2-D array).
- make_deck(src, dst, overrides): copy an input deck, setting block/key = value pairs.
- run(...): run the code in a directory, return (rc, wall seconds, log text).
- compare_dirs(a, b): largest absolute difference over every .bin and .hst file pair.
- radwave_root(...): the analytic linear radiation-acoustic wave (frequency, eigenvector).
- lm_fit(res, p): a small Levenberg-Marquardt least-squares fit.
"""
import contextlib
import glob
import hashlib
import os
import re
import shutil
import subprocess
import time

import numpy as np

import pool


def read_bin(path):
    """Read one AthenaK binary dump (format 1.1 / 1.2) into global arrays."""
    with open(path, 'rb') as fp:
        size = os.fstat(fp.fileno()).st_size
        if fp.readline().split()[0] != b'Athena':
            raise ValueError('%s: not an AthenaK binary dump' % path)
        npar = int(fp.readline().split(b'=')[-1])
        par = {}
        for _ in range(npar - 1):
            k, v = [x.strip() for x in fp.readline().decode().split('=')]
            par[k] = v
        coord_arrays = int(par.get('coordinate arrays', '0')) == 1
        lsz, vsz = int(par['size of location']), int(par['size of variable'])
        fp.readline()   # number of variables
        names = [v.decode() for v in fp.readline().split()[1:]]
        deck = parse_deck_text(fp.read(int(fp.readline().split(b'=')[-1])).decode())
        nx = [int(deck['mesh']['nx%d' % d]) for d in (1, 2, 3)]
        mb = [int(deck['meshblock'].get('nx%d' % d, nx[d - 1])) for d in (1, 2, 3)]
        vdt = np.float64 if vsz == 8 else np.float32
        # (a panel's MeshBlocks: consecutive in the file, their locations its own)
        cub = deck['mesh'].get('use_cubed_sphere') == 'true'
        nbp = (nx[0]//mb[0])*(nx[1]//mb[1])*(nx[2]//mb[2])
        out = {n: np.zeros(((6 if cub else 1)*nx[2], nx[1], nx[0])) for n in names}
        nb, blk, ncell = 0, [], 0
        while fp.tell() < size:
            ind = np.frombuffer(fp.read(24), dtype=np.int32).astype(np.int64)
            lx = np.frombuffer(fp.read(16), dtype=np.int32)   # logical location, level
            fp.read(6*lsz)                                      # MeshBlock extent
            n1, n2, n3 = ind[1] - ind[0] + 1, ind[3] - ind[2] + 1, ind[5] - ind[4] + 1
            if coord_arrays:   # x1f, x1v, x2f, ... (one MeshBlock along x1)
                x = np.frombuffer(fp.read((2*(n1 + n2 + n3) + 3)*lsz),
                                  np.float64 if lsz == 8 else np.float32)
                out['_x1f'], out['_x1v'] = x[:n1 + 1], x[n1 + 1:2*n1 + 1]
            a = np.fromfile(fp, dtype=vdt, count=n1*n2*n3*len(names))
            a = a.reshape(len(names), n3, n2, n1)
            blk.append((lx, a))
            ncell += n1*n2*n3
            o1, o2, o3 = lx[0]*mb[0], lx[1]*mb[1], lx[2]*mb[2] + (nb//nbp)*nx[2]
            nb += 1
            for v, n in enumerate(names * ('layer_f' not in deck['mesh'])):
                out[n][o3:o3 + n3, o2:o2 + n2, o1:o1 + n1] = a[v]
    if 'layer_f' not in deck['mesh'] and ncell != out[names[0]].size:
        raise ValueError('%s: its MeshBlocks hold %d cells, the mesh %d' % (
            path, ncell, out[names[0]].size))
    if 'layer_f' in deck['mesh']:   # (a row's factor from its MeshBlock count)
        lx1 = sorted({int(lx[0]) for lx, _ in blk})
        nbr = [sum(1 for lx, _ in blk if lx[0] == r) for r in lx1]
        d3 = nx[2] > 1
        # (the cubed sphere: a row's panels one after the other in the file, stacked
        # along x3 as above)
        npn = 6 if cub else 1
        out = {n: np.zeros((npn*nx[2], nx[1], mb[0]*len(lx1))) for n in names}
        out['_rows'] = []
        for q, r in enumerate(lx1):
            f = int(round((npn*nbp*mb[0]//nx[0]//nbr[q])**(0.5 if d3 else 1.0)))
            row = {'f': f, 'i0': q*mb[0]}
            row.update({n: np.zeros((npn*max(nx[2]//f, 1), nx[1]//f, mb[0]))
                        for n in names})
            for b, (lx, a) in enumerate([x for x in blk if x[0][0] == r]):
                o2, o3 = lx[1]*mb[1], lx[2]*mb[2] + (b*npn//nbr[q])*max(nx[2]//f, 1)
                for v, n in enumerate(names):
                    row[n][o3:o3 + mb[2], o2:o2 + mb[1]] = a[v]
            for n in names:
                g = np.repeat(row[n], f, axis=1)
                out[n][:, :, q*mb[0]:(q + 1)*mb[0]] = np.repeat(g, f, axis=0) if d3 else g
            out['_rows'].append(row)
    out['time'] = float(par['time'])
    out['cycle'] = int(par['cycle'])
    out['_names'] = names
    return out


def read_blocks(path):
    """Read one AthenaK binary dump as [(x1min, x1max, x2min, x2max, x3min, x3max),
    {variable: (n3, n2, n1)}] per MeshBlock, in file order."""
    out = []
    with open(path, 'rb') as fp:
        size = os.fstat(fp.fileno()).st_size
        fp.readline()
        npar = int(fp.readline().split(b'=')[-1])
        par = dict([x.strip() for x in fp.readline().decode().split('=')]
                   for _ in range(npar - 1))
        lsz, vsz = int(par['size of location']), int(par['size of variable'])
        fp.readline()
        names = [v.decode() for v in fp.readline().split()[1:]]
        fp.read(int(fp.readline().split(b'=')[-1]))
        ldt, vdt = [np.float64 if z == 8 else np.float32 for z in (lsz, vsz)]
        while fp.tell() < size:
            ind = np.frombuffer(fp.read(24), dtype=np.int32).astype(np.int64)
            fp.read(16)
            ext = np.frombuffer(fp.read(6*lsz), dtype=ldt)
            n1, n2, n3 = ind[1] - ind[0] + 1, ind[3] - ind[2] + 1, ind[5] - ind[4] + 1
            if int(par.get('coordinate arrays', '0')) == 1:
                fp.read((2*(n1 + n2 + n3) + 3)*lsz)
            a = np.fromfile(fp, dtype=vdt, count=n1*n2*n3*len(names))
            a = a.reshape(len(names), n3, n2, n1)
            out.append((ext, {n: a[v] for v, n in enumerate(names)}))
    return out


def parse_deck_text(text):
    """{block: {key: value}} of an input deck's text (comments dropped)."""
    d, blk = {}, None
    for ln in text.splitlines():
        ln = ln.split('#')[0].strip()
        m = re.match(r'<(\w+)>', ln)
        if m:
            blk = m.group(1)
            d.setdefault(blk, {})
        elif blk and '=' in ln:
            k, v = ln.split('=', 1)
            d[blk][k.strip()] = v.strip()
    return d


def read_hst(path):
    """(labels, data) of a history file; labels from its '# [n]=name' header line."""
    labels = []
    with open(path) as f:
        for ln in f:
            if ln.startswith('#') and '[' in ln:
                labels = [x.split('=')[1].strip() for x in ln.split('[')[1:]]
    return labels, np.atleast_2d(np.loadtxt(path))


def make_deck(src, dst, overrides=None, drop=()):
    """Copy deck src to dst with block/key = value overrides (added if absent; value None:
    the key removed) and the blocks named in drop (e.g. 'output3') removed."""
    want = {}
    for bk, v in (overrides or {}).items():
        b, k = bk.split('/', 1)
        want.setdefault(b, {})[k] = None if v is None else str(v)
    out, blk, seen = [], None, set()
    for ln in open(src).read().splitlines():
        m = re.match(r'\s*<(\w+)>', ln)
        if m:
            if blk in want:
                out += ['%s = %s' % kv for kv in want[blk].items()
                        if (blk, kv[0]) not in seen and kv[1] is not None]
            blk = m.group(1)
            if blk in drop:
                continue
            out.append(ln)
            continue
        if blk in drop:
            continue
        m = re.match(r'\s*(\w+)\s*=', ln)
        if m and blk in want and m.group(1) in want[blk]:
            if want[blk][m.group(1)] is not None:
                out.append('%s = %s' % (m.group(1), want[blk][m.group(1)]))
            seen.add((blk, m.group(1)))
            continue
        out.append(ln)
    if blk in want:
        out += ['%s = %s' % kv for kv in want[blk].items()
                if (blk, kv[0]) not in seen and kv[1] is not None]
    have = set(re.findall(r'^\s*<(\w+)>', '\n'.join(out), re.M))
    for b in want:
        if b not in have:
            out += ['<%s>' % b] + ['%s = %s' % kv for kv in want[b].items()
                                   if kv[1] is not None]
    with open(dst, 'w') as f:
        f.write('\n'.join(out) + '\n')


NO_ROOM = ('no memory left on the GPU|failed to allocate|out of memory|OutOfMemory|'
           'cudaErrorMemoryAllocation')


def files(d):
    return [os.path.join(p, f) for p, _, fs in os.walk(d) for f in fs]


def run(exe, rundir, args, ranks=1, threads=1, mpirun='mpirun', timeout=3600,
        env_add=None, name='', kind=''):
    """Run exe with args in rundir; returns (returncode, wall seconds, log text).  Under
    run_tests.py --pool it waits for its place on this machine first; a run that found the
    card's memory full runs once more with a card to itself.  kind: which binary
    exe is; with it another test's run of the same deck may serve (pool.shared)."""
    os.makedirs(rundir, exist_ok=True)
    cmd = list(exe) + list(args)
    if ranks > 1:
        cmd = mpirun.split() + ['-np', str(ranks)] + cmd
    env = dict(os.environ, OMP_NUM_THREADS=str(threads), OMP_PROC_BIND='false')
    for k, v in (env_add or {}).items():   # (a value set by the caller is kept)
        env.setdefault(k, v)
    if ranks > 1:   # (Open MPI: more ranks than the job's slots are allowed)
        env.setdefault('OMPI_MCA_rmaps_base_oversubscribe', '1')
        env.setdefault('OMPI_MCA_hwloc_base_binding_policy', 'none')
    if ranks == 1:
        # a single-rank run started without mpirun inside a Slurm job: the MPI library
        # would try to join the job's PMI and abort, so it runs as a singleton
        # (Open MPI would also bind the singleton to one core: binding off)
        env = {k: v for k, v in env.items() if not k.startswith(('SLURM', 'PMI')) and
               not (k.startswith('OMPI') and not k.startswith('OMPI_MCA'))}
        env.setdefault('OMPI_MCA_hwloc_base_binding_policy', 'none')
    before = set(files(rundir))
    key = ''   # (the same for the same run of two tests; a restart is never shared: its
    # file is not in the key; nor a run beside other files, as rst_fail's)
    if kind and '-r' not in cmd and [os.path.basename(f) for f in before] == ['in.athinput']:
        key = hashlib.sha1(repr((
            kind, ranks, threads, args, sorted((env_add or {}).items()),
            open(os.path.join(rundir, 'in.athinput')).read())).encode()).hexdigest()[:12]
    for alone in (False, True):
        with (pool.Slot(name, ranks, alone, key,
                        os.path.join(os.path.abspath(rundir), 'run.log')) if 'VETT_POOL' in env else
              contextlib.nullcontext({})) as place:
            t0 = time.time()
            if 'same' in place:   # (another test has made this run)
                shutil.copytree(place['same'], rundir, symlinks=True, dirs_exist_ok=True)
                rc = 0
                break
            with open(os.path.join(rundir, 'run.log'), 'w') as log:
                try:
                    rc = subprocess.call(cmd, cwd=rundir, stdout=log, timeout=timeout,
                                         stderr=subprocess.STDOUT, env=dict(env, **place))
                except subprocess.TimeoutExpired:
                    rc = 'timeout'
            if place.get('keep') and not rc:   # (another test wants it: a copy, as the
                # test's own folder goes)
                shutil.copytree(rundir, place['keep'] + '.part', symlinks=True)
                os.rename(place['keep'] + '.part', place['keep'])
        txt = open(os.path.join(rundir, 'run.log'), errors='replace').read()
        if not place or not rc or alone or not re.search(NO_ROOM, txt):
            break
        for f in set(files(rundir)) - before:
            os.remove(f)
    txt = open(os.path.join(rundir, 'run.log'), errors='replace').read()
    if os.environ.get('VETT_RUNLOG'):   # (slurm_suite.py: the cores a test keeps busy)
        with open(os.environ['VETT_RUNLOG'], 'a') as f:
            f.write('%.1f %.1f %d %d %s %s\n' % (t0, time.time(), ranks, threads, rc,
                                                 rundir))
    return rc, time.time() - t0, txt


def bins(d, var=None):
    """Sorted .bin dumps under run dir d (optionally of one output variable)."""
    pat = '*.%s.*.bin' % var if var else '*.bin'
    return sorted(glob.glob(os.path.join(d, '**', pat), recursive=True))


def last_bin(d, var):
    """the last dump of one output variable (with a pool: once run d has ended)"""
    def read():
        fs = bins(d, var)
        if not fs:
            raise FileNotFoundError('no %s dump in %s' % (var, d))
        return read_bin(fs[-1])
    return pool.later(read)


def hsts(d):
    return sorted(glob.glob(os.path.join(d, '*.hst')))


def glob_rst(d):
    return sorted(glob.glob(os.path.join(d, '**', '*.rst'), recursive=True))


def strip_rst(src, dst, keys):
    """Copy restart file src to dst without the keys 'block/key' of its stored input (a
    file written before these keys)."""
    b = open(src, 'rb').read()
    i = b.index(b'<par_end>')
    out, blk = [], None
    for ln in b[:i].decode('latin1').splitlines(True):
        m = re.match(r'\s*<(\w+)>', ln)
        blk = m.group(1) if m else blk
        k = ln.split('=')[0].strip()
        if '%s/%s' % (blk, k) in keys and not m:
            continue
        out.append(ln)
    open(dst, 'wb').write(''.join(out).encode('latin1') + b[i:])


def absdiff(x, y):
    """|x - y|, a non-finite difference (a NaN or inf in either) counted as infinite."""
    d = np.abs(np.asarray(x, dtype=float) - y)
    return np.where(np.isfinite(d), d, np.inf)


def pairs(fa, fb):
    """zip of two equally long, non-empty file lists (a missing or extra dump: an
    error)."""
    if len(fa) != len(fb) or not fa:
        raise RuntimeError('%d dumps against %d' % (len(fa), len(fb)))
    return zip(fa, fb)


_VEC_GROUPS = (('velx', 'vely', 'velz'), ('vet_f1', 'vet_f2', 'vet_f3'),
               ('vet_phi1', 'vet_phi2', 'vet_phi3'), ('mom1', 'mom2', 'mom3'),
               ('bcc1', 'bcc2', 'bcc3'))


def group_scales(get, names, mask=None):
    """{name: scale} of the variables that belong to a group (the rule for tensors): a
    vector triple by its max magnitude, the tensor vet_d11..d33 by its
    max |trace|, so a component that is zero by symmetry is not normalised by its own
    round-off.  get(name) -> array; mask(name) -> boolean array of the cells counted
    (or None).  Variables not listed keep their own max (the caller's default)."""
    sc = {}
    for g in _VEC_GROUPS:
        if all(v in names for v in g):
            m = np.sqrt(sum(np.asarray(get(v), float)**2 for v in g))
            m = m[mask(g[0])] if mask is not None else m
            m = m[np.isfinite(m)]
            s = float(m.max()) if m.size else 0.0
            sc.update((v, s) for v in g)
    if all(v in names for v in ('vet_d11', 'vet_d22', 'vet_d33')):
        tr = np.abs(get('vet_d11') + get('vet_d22') + get('vet_d33'))
        tr = tr[np.isfinite(tr)]
        s = float(tr.max()) if tr.size else 0.0
        sc.update((v, s) for v in names if v.startswith('vet_d') and v[5:].isdigit())
    return sc


def _bin_diff(f, g, dfloor=None):
    """(max |x - y|, max over variables of max |x - y| / scale) of two dumps; scale is
    max |x|, or the group's scale for vectors and the VET tensor (group_scales).  dfloor
    (GPU|CPU pairs): the velocities and momenta of cells at the density floor in either
    dump (dens <= dfloor (1 + 1e-12): round-off chaotic floor gas) are left out, unless
    not finite."""
    x, y = read_bin(f), read_bin(g)
    if x['_names'] != y['_names'] or x['cycle'] != y['cycle'] or any(
            x[k].shape != y[k].shape for k in x['_names']):
        return np.inf, np.inf
    fl = (np.minimum(x['dens'], y['dens']) <= dfloor*(1.0 + 1e-12) if dfloor is not None
          and 'dens' in x['_names'] else False)
    dk = lambda k: absdiff(x[k], y[k])*np.where(  # noqa: E731
        fl & k.startswith(('vel', 'mom')), 0.0, 1.0)
    msk = (lambda k: ~fl if k.startswith(('vel', 'mom')) else np.ones(x[k].shape, bool)
           ) if fl is not False else None
    gs = group_scales(lambda k: x[k], x['_names'], msk)
    d = [(float(np.nan_to_num(dk(k), nan=np.inf).max()),
          gs.get(k, float(np.abs(x[k]).max()))) for k in x['_names']]
    return max(a for a, _ in d), max(a/b if 0 < b < np.inf else a for a, b in d)


def compare_dirs(a, b, *o, **k):
    """compare_now's three numbers; with a pool they are Laters: a test can compare two runs
    and start the next one before they have ended"""
    return pool.later(lambda: compare_now(a, b, *o, **k), 3)


def compare_now(a, b, last_only=False, dfloor=None, skip=(), on=False):
    """(number of file pairs, largest |difference|, largest difference relative to the
    variable's (column's) largest |value|) of the .bin and .hst files of run
    directories a and b.  Default: every file of a against the same file of b.
    last_only (a restarted run b): the last dump of each output variable, and the history
    rows of b against the same number of final rows of a.  on (with last_only): a goes on
    past b's end; its dumps and rows of b's last cycle are the last ones.  A missing
    partner, a different cycle or a different shape, a file (output variable) of b that a
    has not, no file at all, or a non-finite difference counts as an infinite difference.
    dfloor: the dumps'
    floor-gas mask of a GPU|CPU pair (_bin_diff).  skip: history columns left out."""
    n, mx, mr = 0, 0.0, 0.0
    names = lambda d, fs: [os.path.relpath(f, d) for f in fs]  # noqa: E731
    vars_ = sorted({os.path.basename(f).split('.')[1] for f in bins(a)})
    if (vars_ != sorted({os.path.basename(f).split('.')[1] for f in bins(b)}) if last_only
            else names(a, bins(a)) != names(b, bins(b))) or names(a, hsts(a)) != names(
                b, hsts(b)) or not bins(a) + hsts(a):
        return n, np.inf, np.inf
    if last_only:
        pairs = []
        for v in vars_:
            fa, fb = bins(a, v), bins(b, v)
            if on and fb:
                n1 = read_bin(fb[-1])['cycle']
                fa = [f for f in fa if read_bin(f)['cycle'] == n1] or fa
            pairs.append((fa[-1], fb[-1] if fb else None))
    else:
        pairs = [(f, os.path.join(b, os.path.relpath(f, a))) for f in bins(a)]
    for f, g in pairs:
        n += 1
        a_, r_ = (np.inf, np.inf) if not g or not os.path.exists(
            g) else _bin_diff(f, g, dfloor)
        mx, mr = max(mx, a_), max(mr, r_)
    for f in hsts(a):
        g = os.path.join(b, os.path.basename(f))
        n += 1
        if not os.path.exists(g):
            return n, np.inf, np.inf
        (lx, x), y = read_hst(f), read_hst(g)[1]
        # (the run's retries, capped cycles)
        for c in ('dt_capped', 'dt_retry') + tuple(skip):
            if c in lx and x.shape[1] == y.shape[1]:
                q = lx.index(c)
                x, y = np.delete(x, q, 1), np.delete(y, q, 1)
                lx = lx[:q] + lx[q + 1:]
        if on and len(y):
            x = x[x[:, 0] <= y[-1, 0]]
        if last_only and y.shape[1] == x.shape[1] and len(y) <= len(x):
            x = x[len(x) - len(y):]
        if x.shape != y.shape:
            return n, np.inf, np.inf
        d = absdiff(x, y).max(axis=0)
        s = np.abs(x).max(axis=0)
        # '1-mom', '2-mom', '3-mom' (and n-KE ...): one vector, by its max magnitude
        grp = {}
        for q, c in enumerate(lx[:x.shape[1]]):
            if len(c) > 2 and c[0] in '123' and c[1] == '-':
                grp.setdefault(c[2:], []).append(q)
        for qs in grp.values():
            if len(qs) > 1:
                s[qs] = np.sqrt((x[:, qs]**2).sum(axis=1)).max()
        s = np.where(np.isfinite(s), s, 0.0)
        mx = max(mx, float(d.max()))
        mr = max(mr, float(np.max(np.where(s > 0, d/np.where(s > 0, s, 1.0), d))))
    return n, mx, mr


def cell_centres(d):
    """x1, x2, x3 cell centres of the uniform mesh of run directory d's in.athinput."""
    p = parse_deck_text(open(os.path.join(d, 'in.athinput')).read())['mesh']
    out = []
    for k in (1, 2, 3):
        lo, hi, n = float(p['x%dmin' % k]), float(p['x%dmax' % k]), int(p['nx%d' % k])
        out.append(lo + (np.arange(n) + 0.5)*(hi - lo)/n)
    return out


def relax_ode(T0, tot, rho, gm1, rate, t, arad=1.0, nstep=20000):
    """Gas temperature at time t of a uniform gas + radiation box relaxing at constant
    total energy tot = rho T/gm1 + E: de/dt = rate (E - arad T^4), e = rho T/gm1
    (classical RK4).  After more than 25 relaxation times at the equilibrium temperature
    (a stiff case) it returns the equilibrium temperature."""
    lo, hi = 0.0, max(T0, (tot/arad)**0.25)
    for _ in range(200):
        Teq = 0.5*(lo + hi)
        lo, hi = (Teq, hi) if rho*Teq/gm1 + arad*Teq**4 < tot else (lo, Teq)
    if t*rate*(1.0 + 4.0*arad*Teq**3*gm1/rho) > 25.0:
        return Teq

    def f(T):
        return rate*((tot - rho*T/gm1) - arad*T**4)*gm1/rho
    T, h = T0, t/nstep
    for _ in range(nstep):
        k1 = f(T)
        k2 = f(T + 0.5*h*k1)
        k3 = f(T + 0.5*h*k2)
        k4 = f(T + h*k3)
        T += h*(k1 + 2*k2 + 2*k3 + k4)/6.0
    return T


UNREAD_OK = ()   # input keys ('block/key') a test leaves unread on purpose
# a wall table whose donor sums do not hold at every wall point: of the wedge and the
# direction set, not of the run (no table of 6 donors does): not counted; star_run of
# run_tests.py stops at it
WALLS = 'CLEAN WARNING vet_gd_wall_flux: the donor sums do not hold'


def warnings(txt):
    """The number of CLEAN WARNING lines in a log and of the input keys it lists as never
    read (the '### WARNING' of ReportUnreadParameters) other than UNREAD_OK, without
    WALLS."""
    return txt.count('CLEAN WARNING') - txt.count(WALLS) + sum(
        k not in UNREAD_OK for k in re.findall(r'^###   (\w+/\w+) = ', txt, re.M))


def radwave_root(prat, kappa, c, nmu=4, nphi=8, gamma=5.0/3.0):
    """Linear radiation-acoustic wave of wavelength 1 in a uniform gas (rho = T = 1, ideal
    gas, P_rad/P_gas = prat, grey absorption kappa, true c), perturbations exp(i(kx - w
    t)). The gas + moment system of the scheme: the force and the exchange take the
    comoving F0 = F - (4/3) E0 v, the time derivative is the lab flux F's (the radiation's
    inertia), and the closure is the rays' own, P1 = E1/3 + q T1 + r v1, q and r from the
    linear transfer equation along the code's double-Gauss(nmu) x nphi rays with its time
    derivative and the moving gas's source (the radiation's viscosity).  The root of the
    system without these three terms starts an iteration over omega; they change it by up
    to 7 % at c = 10, by 2e-4 at c = 1000 in the suite's cases.
    Returns (omega, arad, eig), eig = the <problem>/radwave_eig_* keys of the acoustic
    root (the right-going root whose phase speed is nearest the gas / mixture speeds)."""
    k, ar = 2.0*np.pi, 3.0*prat
    e0, b = ar, 4.0*ar
    xg, wg = np.polynomial.legendre.leggauss(nmu)
    mu = np.concatenate([h*0.5*(xg + 1.0) for h in (1.0, -1.0)])
    # each ring's nphi azimuths have the same mu along x
    w = np.tile(0.25*wg, 2)
    ik, g1 = 1j*k, gamma - 1.0

    def modes(om):   # omega and the eigenvectors, the rays at om (None: start system)
        s = kappa + 1j*k*mu - (0.0 if om is None else 1j*om/c)
        j0, j1, j2, j3 = [np.sum(w*mu**n/s) for n in range(4)]
        L = np.zeros((5, 5), dtype=complex)   # d/dt (rho, v, T, E, F0) = L (...)
        L[0, 1] = -ik
        L[1, 0], L[1, 2], L[1, 4] = -ik, -ik, kappa/c
        L[2, 1], L[2, 2], L[2, 3] = -ik*g1, -g1*c*kappa*b, g1*c*kappa
        L[3, 1], L[3, 2], L[3, 3], L[3, 4] = -ik*4.0*e0/3.0, c*kappa*b, -c*kappa, -ik
        L[4, 2], L[4, 3], L[4, 4] = -ik*c*c*kappa*b*(j2 - j0/3.0), -ik*c*c/3.0, -c*kappa
        if om is not None:
            L[4, 1] = -ik*c*4.0*kappa*e0*(j3 - j1/3.0)
            L[4] -= 4.0*e0/3.0*L[1]
        lam, vec = np.linalg.eig(L)
        return 1j*lam, vec
    om, vec = modes(None)
    ptot = 1.0 + e0/3.0
    bet = 1.0/ptot
    cmix = np.sqrt((bet + (4.0 - 3.0*bet)**2*g1/(bet + 12.0*g1*(1.0 - bet)))*ptot)
    lo, hi = 0.5*min(1.0, cmix), 1.5*max(1.0, cmix)
    dist = [np.inf if x.real <= 0 else max(lo - x.real/k, x.real/k - hi, 0.0) +
            1e-12*abs(x.imag) for x in om]
    i = int(np.argmin(dist))
    for _ in range(100):
        last = om[i]
        om, vec = modes(last)
        i = int(np.argmin(np.abs(om - last)))
        if abs(om[i] - last) <= 1e-13*abs(last):
            break
    v = vec[:, i]/vec[0, i]
    v[4] += 4.0*e0*v[1]/3.0             # the lab F = F0 + (4/3) E0 v
    eig = {}
    for n, x in zip('vtef', (v[1], v[2], v[3]/e0, v[4]/(c*e0))):
        eig['radwave_eig_%s_re' % n], eig['radwave_eig_%s_im' % n] = x.real, x.imag
    return om[i], ar, eig, cmix


def radmhd_root(prat, kappa, c, mode, theta=0.25*np.pi, b0=None, eta=0.0, ead=0.0,
                gamma=5.0/3.0):
    """Linear radiation-MHD wave of wavelength 1 (rho = T = 1, ideal gas, P_rad/P_gas =
    prat, grey absorption kappa, true c, Eddington closure, field b0 (default: the sound
    speed of gas + radiation) at the angle theta to k in the (n, t) plane, Ohmic eta and
    ambipolar ead), exp(i(kx - w t)): the gas + induction + moment system with the
    comoving F0 = F - (4/3) E0 v and the radiation's inertia (the lab F's time
    derivative).  mode fast | slow (rho, v_n, v_t, B_t, T, E, F0) or alfven (v_s, B_s;
    radiation inert). Returns (omega, arad, eig, b0, left): eig = the
    <problem>/radwave_eig_* keys, left = the left eigenvector, left . (those amplitudes) =
    e^{-i omega t}."""
    k, ar, g1 = 2.0*np.pi, 3.0*prat, gamma - 1.0
    e0, b, ik, m = ar, 4.0*ar, 1j*k, 4.0*ar/3.0
    ptot = 1.0 + e0/3.0
    bet = 1.0/ptot
    cm = np.sqrt((bet + (4.0 - 3.0*bet)**2*g1/(bet + 12.0*g1*(1.0 - bet)))*ptot)
    b0 = cm if b0 is None else b0
    bn, bt, ea = b0*np.cos(theta), b0*np.sin(theta), ead*b0*b0

    def ms(a):   # (slow, fast) speeds for the sound speed a
        s = a*a + b0*b0
        return [np.sqrt(0.5*(s + h*np.sqrt(s*s - 4.0*a*a*bn*bn))) for h in (-1.0, 1.0)]
    if mode == 'alfven':
        L = np.array(
            [[0, ik*bn], [ik*bn, -(eta + ea*np.cos(theta)**2)*k*k]], dtype=complex)
    else:
        L = np.zeros((7, 7), dtype=complex)   # d/dt (rho, vn, vt, Bt, T, E, F0) = L (...)
        L[0, 1] = -ik
        L[1, 0], L[1, 4], L[1, 3], L[1, 6] = -ik, -ik, -ik*bt, kappa/c
        L[2, 3] = ik*bn/(1.0 + m/c**2)
        L[3, 1], L[3, 2], L[3, 3] = -ik*bt, ik*bn, -(eta + ea)*k*k
        L[4, 1], L[4, 4], L[4, 5] = -ik*g1, -g1*c*kappa*b, g1*c*kappa
        L[5, 1], L[5, 4], L[5, 5], L[5, 6] = -ik*m, c*kappa*b, -c*kappa, -ik
        L[6, 5], L[6, 6] = -ik*c*c/3.0, -c*kappa
        L[6] -= m*L[1]
    lam, V = np.linalg.eig(L)
    om = 1j*lam
    if mode == 'alfven':
        i = int(np.argmax(om.real))
    else:
        q = int(mode == 'fast')
        lo, hi = 0.97*ms(1.0)[q], 1.03*ms(cm)[q]
        i = int(np.argmin([np.inf if x.real <= 0 else
                           max(lo - x.real/k, x.real/k - hi, 0.0) + 1e-9*abs(x.imag)
                           for x in om]))
    v, left = V[:, i]/V[0, i], np.linalg.inv(V)[i]*V[0, i]
    if mode == 'alfven':
        a = dict(v=0j, t=0j, e=0j, f=0j, vs=v[0], bs=v[1], fs=m*v[0]/(c*e0))
    else:
        a = dict(v=v[1], t=v[4], e=v[5]/e0, f=(v[6] + m*v[1])/(c*e0), vt=v[2], bt=v[3],
                 ft=m*v[2]/(c*e0))
    eig = {'radwave_eig_d': 0.0} if mode == 'alfven' else {}
    for n, x in a.items():
        eig['radwave_eig_%s_re' % n] = float(x.real)
        eig['radwave_eig_%s_im' % n] = float(x.imag)
    return om[i], ar, eig, b0, left


def lm_fit(res, p, nit=200):
    """Levenberg-Marquardt: the p minimising |res(p)|^2 (finite-difference Jacobian)."""
    p, lam = np.asarray(p, dtype=float), 1e-3
    r = res(p)
    for _ in range(nit):
        J = np.empty((r.size, p.size))
        for i in range(p.size):
            h = 1e-7*max(1.0, abs(p[i]))
            q = p.copy()
            q[i] += h
            J[:, i] = (res(q) - r)/h
        A, g = J.T @ J, J.T @ r
        dA = np.diag(np.maximum(np.diag(A), 1e-12*np.diag(A).max()))
        while lam < 1e12:
            dp = np.linalg.solve(A + lam*dA, -g)
            rn = res(p + dp)
            if rn @ rn < r @ r:
                p, r, lam = p + dp, rn, 0.3*lam
                break
            lam *= 10.0
        else:
            break
        if np.abs(dp).max() <= 1e-13*(1.0 + np.abs(p).max()):
            break
    return p, r
