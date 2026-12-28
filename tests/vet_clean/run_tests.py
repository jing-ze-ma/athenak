#!/usr/bin/env python3
"""run_tests.py: the clean VET radiation test suite (CPU; Python standard library + numpy).

usage: run_tests.py --exe PATH [--quick] [--jobs N] [--threads T] [--only NAME,...]
                    [--workdir DIR] [--mpirun CMD] [--keep] [--record FILE]
                    [--keys 'block/key=value ...'] [--pool CORES[:CARDS[:N]]] [--queue FILE]

Every test writes its runs under WORKDIR/<test>/ and prints one PASS / FAIL line with the
measured numbers and the criterion.  The reference values and tolerances are in
ref/references.json; see README.md for what each test checks and why.
"""  # noqa: E501 (the first line is the --help description)
import argparse
import concurrent.futures as cf
import copy
import functools
import glob
import json
import math
import os
import platform
import re
import shutil
import sys
import threading
import time

# the same analysis bits on every x86 node: numpy's AVX-512 loops (tan, exp, ...) and
# OpenBLAS's per-CPU kernels (radwave's eigenvectors, written into the decks) differ from
# the AVX2 ones in the last bits (idort_beams' sub-samples sit on the beam edges)
if platform.machine() == 'x86_64':
    os.environ.setdefault('NPY_DISABLE_CPU_FEATURES', 'AVX512F AVX512CD AVX512_KNL '
                                                      'AVX512_KNM '
                          'AVX512_SKX AVX512_CLX AVX512_CNL AVX512_ICL AVX512_SPR')
    os.environ.setdefault('OPENBLAS_CORETYPE', 'Haswell')

import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import geotests  # noqa: E402
import pool  # noqa: E402
import vett  # noqa: E402

DECKS = os.path.join(HERE, 'decks')
REF = json.load(open(os.path.join(HERE, 'ref', 'references.json')))


# the tests that ask for the same bits on different numbers of ranks, and the largest number
# they compare: the default, one sum of the lines a rank, gives round-off there (lc_own has
# its limits).  More sums than that only cost time.  A run that is not compared may name 0
SAME_ON_RANKS = dict.fromkeys((
    'layer_sc6', 'layer_phi', 'layer_limits', 'bath_thin', 'ray_start', 'ray_foot_cut',
    'lc_room', 'restart_packed', 'x1_blocks_sp', 'x1_blocks_cs', 'profile_seed', 'wb_sp',
    'wb_cs', 'geo_ranks_cart', 'geo_ranks_sp', 'geo_ranks_spf', 'geo_ranks_cs', 'geo_x1_sp',
    'cross_stall_sp', 'cross_stall_cs',
    'geo_layer_cart', 'geo_layer_sp', 'geo_layer_cs', 'geo_poison_cart', 'geo_poison_sp',
    'geo_poison_cs', 'geo_poison_lay', 'geo_noise_sp', 'geo_noise_cs', 'layer_face',
    'ray_foot_layers'), 4)
SAME_ON_RANKS.update(dict.fromkeys((
    'mpi_ranks', 'dt_retry_rst', 'ray_retry', 'x1_blocks_cart', 'x1_blocks_star',
    'mhd_layout', 'mhd_wrap', 'mhd_vet', 'mhd_rkg', 'mhd_geneos',
    'dfl_cs_mhd', 'geo_ranks_own', 'state_reject', 'ray_cut_restart', 'cart_stretch'), 2),
    hst_ranks=8, star_cs_ring=8,
    # (its two layouts differ by a rounding of the stored rays, 2^-32 of E, or not, with
    # the number of sums: 8.1e-13 at 8, 1.9e-10 at 2, 3.4e-10 at 4)
    advect_face_mhd=8)


# the keys that closure = m1 | fld refuses
NO_RAYS = re.compile(r'rad_vet/(ray_(lc|cut|td)_|(hrflux_)?rays_td_init|'
                     r'closure_(ray_min|redo_min|w_c[01]))')

# how many independent runs of a test go at once (Ctx.runs): what a card or its cores take
AT_ONCE = int(os.environ.get('VET_AT_ONCE', 6))


class Ctx:
    """What every test needs: the binary, its work directory and the run options."""

    def __init__(self, a, name):
        self.name = name
        self.exe = [os.path.abspath(a.exe)]
        self.own = self.exe[0]
        self.star = [os.path.abspath(a.star_exe)] if a.star_exe else None
        self.top = os.path.join(os.path.abspath(a.workdir), name)
        self.pend = []   # --pool: the runs under way
        self.seen = set()   # the directories used
        self.threads = a.threads
        self.jobs = a.jobs
        self.quick = a.quick
        self.mpirun = a.mpirun
        # (a value NONE removes the deck's key: e.g. a ray scheme that forbids it)
        self.keys = {k: (None if v == 'NONE' else v)
                     for k, v in (kv.split('=', 1) for kv in a.keys.split())}
        self.walls = pool.Walls()   # run directory -> its wall seconds (dt_ladder's timeouts)
        self.field = None   # under_mhd: the field's keys by deck, <hydro> read as <mhd>
        self.ref = REF.get(name, {})
        shutil.rmtree(self.top, ignore_errors=True)
        os.makedirs(self.top)

    def on(self, exe):
        """this Ctx with another binary, the same runs and directory (a copy: the threads of
        a test must not see each other's binary)"""
        c = copy.copy(self)
        c.exe = exe
        return c

    @property
    def dir(self):
        """the test's directory with the runs so far in it; top is the name alone"""
        self.join()
        return self.top

    @dir.setter
    def dir(self, d):
        self.top = d

    def join(self):
        """wait for every run and comparison so far; the first error of one that nobody
        asked for"""
        while self.pend or pool.WORK:
            if self.pend:
                self.pend.pop(0).wait()
            else:
                pool.WORK.pop(0)._get()

    def run(self, deck, sub, over=None, args=(), restart=None, ranks=1, timeout=3600,
            env_add=None, wait=False, check=None):
        """Run deck (a file in decks/) with block/key overrides in DIR/sub; returns the
        run directory.  restart = a restart file to continue from instead.  The --keys
        overrides go into every fresh run (the test's own overrides win); a restart takes
        only the test's own overrides, so the --keys never override what the restart file
        stored from the run it continues; a --keys key of a block the run has not is left
        out (a radiation key on a hydro / MHD deck).  A test of SAME_ON_RANKS names
        its ray_lc_leaves in every fresh run (its restarts keep it).
        With --pool the run is only handed over: what comes back is a pool.Run, which waits
        when it is used.  wait: be back after the run's end (a test that expects it to
        fail); check(directory, log): called at its end."""
        if self.field is not None:
            deck, over = self.as_mhd(deck, over or {}, restart)
        own = dict(over or {})
        if self.name in SAME_ON_RANKS and not restart and 'rad_vet/ray_lc_leaves' not in own:
            if re.search(r'^\s*<rad_vet>', open(os.path.join(DECKS, deck)).read(), re.M):
                own['rad_vet/ray_lc_leaves'] = SAME_ON_RANKS[self.name]
        blk = {k.split('/')[0] for k in own} | (set() if restart else set(re.findall(
            r'^\s*<(\w+)>', open(os.path.join(DECKS, deck)).read(), re.M)))
        over = dict({k: v for k, v in self.keys.items() if k.split('/')[0] in blk}, **own)
        d = os.path.join(self.top, sub)
        if os.path.exists(os.path.join(d, 'in.athinput')) or os.path.exists(
                os.path.join(d, 'run.log')):   # (a second run in it: the first is read)
            self.join()
        os.makedirs(d, exist_ok=True)
        if restart:
            argv = ['-r', os.fspath(restart)] + ['%s=%s' % kv for kv in own.items()]
        else:   # (no deck keys the run would not read: a 2-D run's x3 boundaries and
            # MeshBlock size, an output's dt beside a dcycle, the keys of a
            # star_ic_profile or star_ic_equil turned off, f_stretch_r of an unstretched
            # x1, the radwave eigenvector without radwave_eig; a polar x2 reads ix3_bc)
            dk = vett.parse_deck_text(open(os.path.join(DECKS, deck)).read())
            m = dk['mesh']
            if int(over.get('mesh/nx3', m.get('nx3', 1))) == 1:
                over = dict(over, **{'meshblock/nx3': None})
                if over.get('mesh/ix2_bc', m.get('ix2_bc')) != 'polar':
                    over = dict({'mesh/ix3_bc': None, 'mesh/ox3_bc': None}, **over)
            over = dict(over, **{b + '/dt': None for b in set(dk) | {k.split('/')[0] for k
                                 in over} if b.startswith('output') and over.get(
                                     b + '/dcycle', dk.get(b, {}).get('dcycle'))
                                 is not None})
            for f in ('star_ic_profile', 'star_ic_equil'):   # (their keys, off)
                if over.get('problem/' + f) == 'false':
                    over = dict(over, **{'problem/' + k: None for k in set(dk.get(
                        'problem', {})) | {q[8:] for q in over
                                           if q.startswith('problem/')}
                        if k.startswith(f + '_')})
            if over.get('mesh/use_grid_stretch_r') == 'false':
                over = dict(over, **{'mesh/f_stretch_r': None})
            if over.get('problem/radwave_eig') == 'false':
                over = dict({'problem/radwave_eig_%s_%s' % (q, p): None for q in 'eftv'
                             for p in ('re', 'im')}, **over)
            if over.get('rad_vet/closure') in ('m1', 'fld'):   # (no rays: their keys)
                over = dict(over, **{k: None for k in set(over) | {
                    'rad_vet/' + q for q in dk.get('rad_vet', {})} if NO_RAYS.match(k)})
            vett.make_deck(os.path.join(DECKS, deck),
                           os.path.join(d, 'in.athinput'), over)
            argv = ['-i', 'in.athinput']
        exe, field, argv = list(self.exe), self.field, argv + list(args)
        kind = {self.own: 'test', (self.star or [''])[0]: 'star'}.get(exe[0], '')

        def go():
            rc, wall, log = vett.run(exe, d, argv, ranks=ranks,
                                     threads=self.threads, mpirun=self.mpirun,
                                     timeout=timeout, env_add=env_add,
                                     name=self.name + '/' + sub, kind=kind)
            self.walls[d] = wall
            for f in ([os.path.join(p, x) for p, _, y in os.walk(d) for x in y]
                      if field is not None else []):   # (the names the test looks for)
                g = re.sub(r'\.mhd(_[uw]\.|\.hst$)', r'.hydro\1', f)
                if g != f and not os.path.exists(g):
                    os.link(f, g)
            if rc != 0:
                # the code's own words and the line after them before those of MPI
                said = (re.findall(r'^.*FATAL.*(?:\n.*\S.*)?', log, re.M) or
                        re.findall(r'^.*(?:[Ee]rror|ERROR|abort|signal).*$', log, re.M))
                raise RuntimeError('%s: return code %s (see %s/run.log) %s' % (
                    sub, rc, d, ' '.join(said[0].split())[:300] if said else ''))
            # a read outside a shell's slab of the ragged rays returns a stand-in slot: any is
            # a bug (the slab is each array's declared valid range), in every test
            m = re.findall(r'out-of-slab accesses (\S+)', log)
            if m and float(m[-1]) != 0.0:
                raise RuntimeError('%s: %s out-of-slab ray accesses (see %s/run.log)'
                                   % (sub, m[-1], d))
            if check:
                check(d, log)

        if 'VETT_POOL' not in os.environ:
            go()
            return d
        r = pool.Run(d, go)
        if wait or d in self.seen:   # (a second run in the directory of a first one)
            r.wait()
        else:
            self.pend.append(r)
        self.seen.add(d)
        return r

    def as_mhd(self, deck, over, restart):
        """(deck, over) with <mhd> (HLLD, plm) in place of <hydro>, and self.field's keys
        for this deck in a fresh run"""
        t = open(os.path.join(DECKS, deck)).read()
        t = re.sub(r'^<hydro>\n', '<mhd>\nrsolver = hlld\nreconstruct = plm\n', t,
                   flags=re.M)
        t = re.sub(r'\bhydro_([uw])\b', r'mhd_\1', t)
        new = os.path.join(self.top, 'mhd_' + os.path.basename(deck))
        tmp = '%s.%d' % (new, threading.get_ident())
        with open(tmp, 'w') as f:
            f.write(t)
        os.replace(tmp, new)   # (whole at any time: runs at once read it)
        o = {re.sub('^hydro/', 'mhd/', k): (re.sub(r'^hydro_([uw])$', r'mhd_\1', v)
             if isinstance(v, str) else v) for k, v in over.items()}
        return new, (o if restart else dict(o, **self.field.get(deck, {})))

    def runs(self, specs, at_once=AT_ONCE):
        """run the independent specs [(deck, sub, over, kw)] concurrently (each in its own
        directory, as run() one after the other), at most at_once at a time; returns their
        run directories in order"""
        if 'VETT_POOL' in os.environ:
            return [self.run(dk, sub, ov, **kw) for dk, sub, ov, kw in specs]
        with cf.ThreadPoolExecutor(min(len(specs), at_once)) as ex:
            fs = [ex.submit(self.run, dk, sub, ov, **kw) for dk, sub, ov, kw in specs]
            return [f.result() for f in fs]

    def par(self, *parts):
        """the independent parts of a test, functions of a Ctx, side by side (--jobs at
        once), each with a Ctx of its own on the same directory (names of runs must
        differ); returns their results in order"""
        n = len(parts) if 'VETT_POOL' in os.environ else min(self.jobs, len(parts))

        def own(f):
            c = copy.copy(self)
            c.pend, c.jobs = [], max(1, self.jobs//n)
            r = f(c)
            self.pend += c.pend   # (a run nobody asked for still tells its error)
            return r
        with cf.ThreadPoolExecutor(n) as ex:
            return list(ex.map(own, parts))


def rel_drift(x):
    """max |x - x_0| / |x_0| over a history column."""
    return float(np.abs(x - x[0]).max()/abs(x[0]))


def hst_col(path, name):
    lab, a = vett.read_hst(path)
    return a[:, lab.index(name)]


# ---------------------------------------------------------------------------------------
# conservation: closed boxes, energy / angular momentum / mass to round-off

def warn(*dirs):
    """the CLEAN WARNING lines in the logs of these run directories."""
    return pool.later(lambda: sum(vett.warnings(open(os.path.join(
        d, 'run.log')).read()) for d in dirs))


def fofc_cells(d):
    """the first-order cell-stages (FOFC) at the end of the log of run directory d."""
    return float(re.findall(r'FOFC first-order cell-stages=(\S+)',
                            open(os.path.join(d, 'run.log')).read())[-1])


def am_budget(d, base, settled=False):
    """energy, L_z and mass drifts of a closed sph_shell run (problem/am_hist history).
    dLz: the scheme's total L_z (gas + radiation + the L_z ledger of the clean solve,
    column Lz_tot); dLz_gr: gas + radiation only, for information (on the cubed sphere
    Lrz is the cell vector, not the face momenta the scheme conserves: use dLz).
    settled: also dLz_gr1, dLz_gr counted from the end of the first step."""
    u = os.path.join(d, base + '.user.hst')
    e = hst_col(u, 'Eg') + hst_col(u, 'Er')
    lzs = np.abs(hst_col(u, 'Lgz')).max()
    lzt = hst_col(u, 'Lz_tot')[1:]   # (row 0: before the first solve, not yet summed)
    lgr = hst_col(u, 'Lgz') + hst_col(u, 'Lrz')
    m = hst_col(os.path.join(d, base + '.hydro.hst'), 'mass')
    out = dict(dE=rel_drift(e), dM=rel_drift(m),
               dLz=float(np.abs(lzt - lzt[0]).max()/lzs),
               dLz_gr=float(np.abs(lgr - lgr[0]).max()/lzs))
    if settled:
        out['dLz_gr1'] = float(np.abs(lgr[1:] - lgr[1]).max()/lzs)
    return out


# conservation_sp|cs' run, which is the straight run of restart_sp|cs too (dumps at 16 | 8)
SHELL_RUN = {'sp': {'time/nlim': 40, 'output1/dcycle': 16, 'output2/dcycle': 16,
                    'output4/dcycle': 16},
             'cs': {'time/nlim': 12, 'output1/dcycle': 8, 'output2/dcycle': 8}}


def t_conservation_sp(c):
    d = c.run('shell_sp.athinput', 'run', SHELL_RUN['sp'])
    return am_budget(d, 'sp')


def t_conservation_cs(c):
    d = c.run('shell_cs.athinput', 'run', SHELL_RUN['cs'])
    return am_budget(d, 'cs')


def t_layer_lz(c):
    """the closed rotating shells with 2:1 layers (sp: periodic theta; cs; both also with
    the thin share in every cell), 12 cycles: dE and dLz_gr, the L_z of gas + radiation
    WITHOUT the ledger, which books a loss at the 2:1 faces and so hides it in Lz_tot.
    flat: the thin share without layers (one w in both copies of a wall's and a panel
    seam's face).  The L_z that the thin share takes off the radiation stays in the
    ledger: dLz_gr is bounded at 3 x its measured value, dLz_gr1 (from the end of step
    1) at round-off in the default cases, whose faces have w = 0 from then on."""
    lay = {'mesh/nx2': 16, 'mesh/nx3': 16, 'mesh/layer_f': '2:1', 'time/nlim': 12}
    sp = dict(lay, **{'meshblock/nx1': 16, 'mesh/layout_tile_x1': 16,
                      'mesh/layer_x1': 3.0,
                      'mesh/ix2_bc': 'periodic', 'mesh/ox2_bc': 'periodic'})
    cs = dict(lay, **{'meshblock/nx1': 8, 'mesh/layout_tile_x1': 8, 'mesh/layer_x1': 2.0})
    thin = {'rad_vet/closure_w_c0': 1e-3, 'rad_vet/closure_w_c1': 0.02}
    flat = {'mesh/layer_f': None, 'mesh/layer_x1': None}
    out = {}
    for g, n, o in (('sp', 'sp', sp), ('sp', 'sp_thin', dict(sp, **thin)), ('cs', 'cs',
                                                                            cs),
                    ('cs', 'cs_thin', dict(cs, **thin)),
                    ('sp', 'sp_flat', dict(sp, **dict(thin, **flat))),
                    ('cs', 'cs_flat', dict(cs, **dict(thin, **flat)))):
        d = c.run('shell_%s.athinput' % g, n, o)
        a = pool.later(lambda d=d, g=g: am_budget(d, g, True))
        out.update({n + '_' + k: a[k] for k in ('dE', 'dLz_gr', 'dLz_gr1')})
    return out


C6 = {}   # (the C6 recipe = the code defaults)


def t_layer_sc6(c):
    """the overlap SC foot and C6 (the code defaults) on layered meshes and several
    MeshBlocks along x1: the closed rotating
    shells of layer_lz, 4 cycles (layer_lz's sp and cs are sp_lat and cs_lay over 12),
    verbose 2.  Per case dE, dM, dLz_gr (gas + radiation,
    no ledger): sp_lat 2:1 lateral layers, sp_iso with layer_f1 2:1 too, sp_x1b two
    MeshBlocks along x1, cs_x1b the same on the cubed sphere, cs_lay 2:1 layers on the
    cubed sphere, sp_pol 2:1 layers with the poles (overlap foot), sp_mix / cs_mix a layer
    coarser laterally and finer in x1 than its neighbour (layer_f 2:1, layer_f1 1:2).
    dE, dM and dLz_gr1 are the drifts of these 4 cycles times 8/4 (dLz_gr1, from the end of
    cycle 1: 7/3): what 8 cycles would add up, which the limits are for.
    ranks: all but sp_iso and sp_x1b 1 | 4 ranks bitwise; restart: the same from their
    files of cycle 2, when the lines have both old lights."""
    v = dict(C6, **{'rad_vet/verbose': 2, 'time/nlim': 4})
    ov = dict(v)
    lat = {'mesh/nx2': 8, 'mesh/nx3': 8, 'meshblock/nx2': 4, 'meshblock/nx3': 4,
           'mesh/layout_tile': 4, 'mesh/layer_f': '2:1', 'mesh/layer_x1': 3.0,
           'meshblock/nx1': 16, 'mesh/layout_tile_x1': 16, 'mesh/ix2_bc': 'periodic',
           'mesh/ox2_bc': 'periodic'}
    iso = dict(lat, **{'mesh/layer_f1': '2:1', 'meshblock/nx1': 8,
                       'mesh/layout_tile_x1': 8})
    x1b = {'meshblock/nx1': 16, 'mesh/layout_tile_x1': 16, 'mesh/ix2_bc': 'periodic',
           'mesh/ox2_bc': 'periodic'}
    cx1b = {'meshblock/nx1': 8, 'mesh/layout_tile': None, 'mesh/layout_tile_x1': 8}
    clay = {'mesh/nx2': 16, 'mesh/nx3': 16, 'mesh/layer_f': '2:1', 'mesh/layer_x1': 2.0,
            'meshblock/nx1': 8, 'mesh/layout_tile_x1': 8}
    pol = dict(lat, **{'mesh/x2min': 0.0, 'mesh/x2max': np.pi, 'mesh/ix2_bc': 'polar',
                       'mesh/ox2_bc': 'polar', 'mesh/use_polar_boundary': 'true',
                       'mesh/x3max': 2.0*np.pi, 'mesh/nx3': 16})
    mix = {'mesh/layer_f1': '1:2', 'meshblock/nx1': 8, 'mesh/layout_tile_x1': 8}
    cases = (('sp', 'sp_lat', dict(ov, **lat)), ('sp', 'sp_iso', dict(ov, **iso)),
             ('sp', 'sp_mix', dict(dict(ov, **lat), **mix)),
             ('cs', 'cs_mix', dict(dict(ov, **clay), **mix, **{'mesh/nx1': 32})),
             ('sp', 'sp_x1b', dict(ov, **x1b)), ('cs', 'cs_x1b', dict(ov, **cx1b)),
             ('cs', 'cs_lay', dict(ov, **clay)), ('sp', 'sp_pol', dict(ov, **pol)))
    out, logs, rk = {}, [], []
    again = [cases[q] for q in (0, 2, 3, 5, 6, 7)]
    w = {'output9/file_type': 'rst', 'output9/dcycle': 2}
    dk = 'shell_%s.athinput'
    ds = c.runs([(dk % g, n, dict(o, **(w if (g, n, o) in again else {})), {})
                 for g, n, o in cases] +
                [(dk % g, n + '_np4', o, {'ranks': 4}) for g, n, o in again], c.jobs)
    ds, np4 = ds[:len(cases)], ds[len(cases):]
    for d, (g, n, o) in zip(ds, cases):
        a = am_budget(d, g, True)
        for k, q in (('dE', 2.0), ('dM', 2.0), ('dLz_gr', 1.0), ('dLz_gr1', 7.0/3.0)):
            out[n + '_' + k] = q*a[k]
        logs.append(open(os.path.join(d, 'run.log')).read())
    go = c.runs([('', n + '_r', {'output9/dcycle': 1000}, {'restart': os.path.abspath(
        vett.glob_rst(ds[cases.index((g, n, o))])[1])})   # (start, middle, end)
                 for g, n, o in again], c.jobs)
    for d, b, (g, n, o) in zip(np4, go, again):
        a = ds[cases.index((g, n, o))]
        rk.append(vett.compare_dirs(a, d)[1])
        out[n + '_restart'] = vett.compare_dirs(a, b, last_only=True)[1]
    out['ranks'] = max(rk)
    out['warnings'] = sum(vett.warnings(q) for q in logs)
    return out


def t_rot_bath_rst(c):
    """rotating gas with an x1 Marshak end (its bath gives light to the lines; reflect ends
    have none, and a restart check there would pass whatever the bath does): sp, cs,
    4 ranks, 4 cycles straight against 2 + 2 through a restart: the
    largest difference of the last dumps, 0 = bitwise."""
    o = {'rad_vet/implicit_bc_x1max': 'marshak'}
    g4 = {'sp': {'meshblock/nx1': 16, 'meshblock/nx3': 4, 'mesh/layout_tile': 4,
                 'mesh/layout_tile_x1': 16},
          'cs': {'meshblock/nx1': 8, 'mesh/layout_tile': None, 'mesh/layout_tile_x1': 8}}
    return {g + '_overlap': restart_pair(c, 'shell_%s.athinput' % g, 4, 2, dict(
        o, **g4[g]), 4, g + '_')['maxdiff'] for g in ('sp', 'cs')}


def t_rst_fail(c):
    """a restart file that cannot be written stops the run (rule 12; PRODLAND3 saw runs go
    on without rst at a full HOME quota): 'ro' a read-only rst/ (open), 'full' a file size
    limit of 2 MB (ulimit -f, SIGXFSZ ignored: the write gets EFBIG, as at a full disk;
    the first rst fits, the next not; PMIx's shared-memory store off, it would hit the
    limit).  1 = rc != 0 and the FATAL; ok: the same run with nothing in the way (rc 0,
    the number of rst written)."""
    o = {'time/nlim': 2, 'output9/file_type': 'rst', 'output9/dcycle': 1}
    out = {'ok': len(vett.glob_rst(c.run('shell_sp.athinput', 'rst_ok', o)))}
    exe = c.exe
    for t, msg in (('ro', 'could not be opened'), ('full', 'failed (disk full')):
        r = os.path.join(c.dir, 'rst_' + t, 'rst')
        os.makedirs(r, exist_ok=True)
        if t == 'ro':
            os.chmod(r, 0o555)
        else:
            w = os.path.join(c.dir, 'rst_' + t, 'lim.sh')
            open(w, 'w').write('#!/bin/bash\nexport PMIX_MCA_gds=hash\ntrap "" XFSZ; '
                               'ulimit -f 2048; '
                               'exec %s "$@"\n'
                               % exe[0])
            os.chmod(w, 0o755)
            c.exe = [w]
        out[t] = 0
        try:
            c.run('shell_sp.athinput', 'rst_' + t, o, wait=True)
        except RuntimeError:
            log = open(os.path.join(c.dir, 'rst_' + t, 'run.log')).read()
            out[t] = int('FATAL' in log and msg in log)
        os.chmod(r, 0o755)
        c.exe = exe
    return out


def t_layer_phi(c):
    """the new SC foot and C6 keep the phi mirror across 2:1 layer interfaces on a wedge
    (periodic theta): light streams out from a bath of E = 1 at x1min to one of 1e-3 at
    x1max, 2 cycles; per shell L3 = sum F3 r sin(theta) dV / sum E r dV is 0 by symmetry.
    l3_212: layer_f 2:1:2 (coarse -> fine and fine -> coarse interfaces), l3_bsg: the bsg
    layout (2:1:2, layer_rows 1:2:1, column order); ranks: bsg 1 | 4 ranks bitwise.
    _now: without old light, which is kept in floats: the lines' places alone."""
    o = dict(C6, **{'rad_vet/implicit_ebath_x1max': 1e-3,
                    'mesh/use_polar_boundary': 'false',
                    'mesh/x1min': 1.0, 'mesh/x1max': 4.0, 'mesh/nx1': 48,
                    'mesh/x2min': 0.5*np.pi - 0.4, 'mesh/x2max': 0.5*np.pi + 0.4,
                    'mesh/ix2_bc': 'periodic', 'mesh/ox2_bc': 'periodic', 'mesh/nx2': 32,
                    'mesh/nx3': 32, 'mesh/x3max': np.pi/3.0, 'meshblock/nx1': 16,
                    'meshblock/nx2': 8, 'meshblock/nx3': 8, 'mesh/layout_tile_x1': 16,
                    'mesh/layout_invariant_mode': 'tile', 'mesh/layout_tile': 8,
                    'mesh/layer_f': '2:1:2',
                    'mesh/layer_x1': '2.0:3.0', 'time/nlim': 2})
    bsg = dict(o, **{'mesh/x1max': 5.0, 'mesh/nx1': 64, 'mesh/layer_rows': '1:2:1',
                     'mesh/layer_x1': '2.3:3.9', 'mesh/layer_order': 'column'})
    out, ds = {}, []
    off = {'rad_vet/ray_lc_old': 0}
    for n, q in (('212', o), ('bsg', bsg), ('212_now', dict(o, **off)),
                 ('bsg_now', dict(bsg, **off))):
        d = c.run('bath_uniform.athinput', n, q)
        a = {}
        for ext, x in vett.read_blocks(vett.bins(d, 'vet')[-1]):
            n2, n1 = x['vet_e'].shape[1:]
            r1, t1 = np.linspace(ext[0], ext[1], n1 +
                                 1), np.linspace(ext[2], ext[3], n2 + 1)
            r, s = 0.5*(r1[1:] + r1[:-1]), np.sin(0.5*(t1[1:] + t1[:-1]))[None, :, None]
            dv = ((r1[1:]**3 - r1[:-1]**3)*r)[None, None, :]*(np.cos(t1[:-1]) -
                                                              np.cos(t1[1:]))[None, :,
                                                                              None]
            for i in range(n1):
                b = a.setdefault(round(r[i], 9), np.zeros(2))
                b += [(x['vet_f3']*s*dv)[:, :, i].sum(), (x['vet_e']*dv)[:, :, i].sum()]
        out['l3_' + n] = max(abs(b[0])/b[1] for b in a.values())
        ds.append(d)
    out['ranks'] = vett.compare_dirs(ds[1], c.run('bath_uniform.athinput', 'bsg_np4', bsg,
                                                  ranks=4))[1]
    out['warnings'] = warn(*ds)
    return out


def t_bath_thin(c):
    """a bath far above the flux on cells of .1 mean free paths, steps of 1e4 light-crossings
    of a cell: a slab (r 1000 to 1001, 12 cells) with the flux c 1e-4 from below (scattering,
    the gas held) and E = 1 on its open top.  Its light in balance is E = 1 + 2e-4 at the top
    and stays there: e_off the largest |E_top - 1| of the last 20 of 120 steps, swing the
    largest second difference in time of ln E_top there.  (The outflow as one ratio to E, the
    bath's light in it: E_top grew off by 2 % a step, BathRows.)  low_*: the bath from below,
    out through the open top; abs_*: absorbing gas that moves and is heated, steps of 100.
    That case also on 4 MeshBlocks on 1 and 4 ranks, a restart (8 + 8, from the file of the
    4 MeshBlocks' run) and a forced dt_retry with factor 1: bitwise."""
    o = {'mesh/nx1': 12, 'mesh/x1min': 1000, 'mesh/x1max': 1001, 'mesh/nx2': 16,
         'mesh/nx3': 16, 'meshblock/nx1': 12, 'meshblock/nx2': 16, 'meshblock/nx3': 16,
         'mesh/use_polar_boundary': 'false', 'mesh/ix2_bc': 'periodic',
         'mesh/ox2_bc': 'periodic', 'mesh/x2min': 0.5*np.pi - 0.8,
         'mesh/x2max': 0.5*np.pi + 0.8, 'mesh/x3max': 2.0,
         'mesh/layout_invariant_mode': 'tile', 'mesh/layout_tile': 8,
         'mesh/use_grid_stretch_r': 'true', 'mesh/f_stretch_r': -0.0009995003330834,
         'rad_vet/kappa_s': 1.2e-12,
         'rad_vet/implicit_cfl': 1e4, 'time/nlim': 120, 'problem/gas_rho': 1e12,
         'problem/gas_teq': 'false', 'problem/gas_temp': 1e-14}
    top = dict(o, **{'rad_vet/implicit_bc_x1min': 'flux',
                     'rad_vet/implicit_flux_x1min': 1e-3})
    low = dict(o, **{'rad_vet/implicit_ebath_x1max': 0.0})
    out, ds = {}, []
    ab = dict(top, **{'rad_vet/kappa_s': 0.0, 'rad_vet/kappa_p': 1.2e-12, 'rad_vet/arad': 1e32,
                      'problem/gas_teq': 'true', 'problem/gas_vr': 1e-4,
                      'rad_vet/gas_feedback': 'true', 'rad_vet/implicit_cfl': 100.0,
                      'time/dt_retry': 'true', 'time/nlim': 16})
    mb = dict(ab, **{'meshblock/nx2': 8, 'meshblock/nx3': 8})
    w = {'output9/file_type': 'rst', 'output9/dcycle': 8}
    two = [c.run('bath_uniform.athinput', n + 'run', q) for n, q in (('', top), ('low_', low))]
    a, b, b4, r = [c.run('bath_uniform.athinput', *q[:2], ranks=q[2]) for q in (
        ('abs', ab, 1), ('abs_mb', dict(mb, **w), 1), ('abs_np4', mb, 4), ('abs_retry', dict(
            ab, **{'time/dt_retry_force_cycle': 4, 'time/dt_retry_force_fac': 1.0}), 1))]
    for n, d in zip(('', 'low_'), two):
        e = np.array([vett.read_bin(f)['vet_e'][:, :, -1].mean()
                      for f in vett.bins(d, 'vet')[-22:]])
        if not n:
            out['e_off'] = abs(e - 1.0).max()
        out[n + 'swing'] = abs(np.diff(np.log(np.maximum(e, 1e-300)), 2)).max()
        ds.append(d)
    out['abs_blocks'] = vett.compare_dirs(a, b)[1]
    out['abs_ranks'] = vett.compare_dirs(b, b4)[1]
    out['abs_retry'] = vett.compare_dirs(a, r)[1]
    f = os.path.abspath(vett.glob_rst(b)[1])   # (start, middle, end)
    out['abs_restart'] = vett.compare_dirs(a, c.run('', 'rst_restarted', {
        'output9/dcycle': 1000000}, restart=f), last_only=True)[1]
    out['warnings'] = warn(*ds, a, b)
    return out


# L_z-exact caps and cuts (read only when named)

LZ_KEYS = {'hydro/eos': 'general',
           'hydro/floor_from_ekin': 'true', 'hydro/vceil': 5e-3, 'units/length_cgs': 1.0,
           'units/mass_cgs': 1.0, 'units/time_cgs': 1.0}
LZ_FC = {'rad_vet/floorcap_rho': 1e30, 'rad_vet/floorcap_v': 5e-3,
         'rad_vet/floorcap_lz': 'true'}


def t_conservation_lz(c):
    """the closed rotating shells with the L_z-exact floor caps on (floor_from_ekin with
    vceil 5e-3 below the shell's speeds; the floor-gas cap of every cell, floorcap_lz,
    on both meshes):
    energy, mass and L_z drifts as conservation_sp, plus dLz_gr (gas + radiation, no
    ledger); restart (8 + 8 = 16 cycles) and a forced dt_retry
    with factor 1 at cycle 4 with the same keys: bitwise."""
    ns = {}
    sp = dict(LZ_KEYS, **dict(LZ_FC, **ns))
    out = {'sp_' + k: v for k, v in
           am_budget(c.run('shell_sp.athinput', 'sp', dict(sp, **{'time/nlim': 40})),
                     'sp').items()}
    out.update({'cs_' + k: v for k, v in
                am_budget(c.run('shell_cs.athinput', 'cs',
                                dict(LZ_KEYS, **dict(LZ_FC, **dict(ns, **{
                                    'time/nlim': 12})))),
                          'cs').items()})
    out['restart_maxdiff'] = restart_pair(c, 'shell_sp.athinput', 16, 8, sp)['maxdiff']
    o = dict(sp, **{'time/nlim': 16, 'time/dt_retry': 'true'})
    a = c.run('shell_sp.athinput', 'r_straight', o)
    b = c.run('shell_sp.athinput', 'r_retry1',
              dict(o, **{'time/dt_retry_force_cycle': 4, 'time/dt_retry_force_fac': 1.0}))
    out['retry_maxdiff'] = vett.compare_dirs(a, b)[1]
    out['warnings'] = warn(*[os.path.join(c.dir, t) for t in
                             ('sp', 'cs', 'r_straight', 'r_retry1')])
    return out


def t_mpi_ranks(c):
    """2 MPI ranks against 1 on the same MeshBlocks, every reduced print and the keys that
    have one on: the conservation_lz keys with the floor-gas cap on spherical polar (2
    blocks along phi) and the cubed sphere, and floor_pay with floor_audit_worst: the
    dumps and histories (hydro, user) bitwise (maxdiff), no CLEAN WARNING.  blk: the star
    keys, 4 MeshBlocks on 2 ranks against 1 block on 1. A collective that only one rank
    calls hangs (the run is stopped)."""
    fc = dict(LZ_FC, **{'rad_vet/floorcap_rho': 100.0,
                        'rad_vet/floorcap_report': 1, 'rad_vet/verbose': 2,
                        'hydro/floor_audit': 1,
                        'time/nlim': 6})
    sp = {'mesh/nx3': 16, 'meshblock/nx3': 8, 'mesh/nghost': 3}
    pay = {'hydro/eos': 'general', 'units/length_cgs': 1.0, 'units/mass_cgs': 1.0,
           'units/time_cgs': 1.0, 'hydro/tfloor': 1.00001e-4, 'time/nlim': 6,
           'hydro/floor_pay': 'rad_column', 'hydro/floor_pay_skip': 'true',
           'hydro/dfloor_flux_limit': 'true', 'hydro/floor_audit': 1,
           'hydro/floor_audit_worst': 'true', 'rad_vet/verbose': 2}
    blk = {'mesh/nghost': 3, 'mesh/nx2': 16, 'mesh/nx3': 16, 'meshblock/nx2': 16,
           'meshblock/nx3': 16, 'mesh/layout_invariant_mode': 'tile',
           'mesh/layout_tile': 8, 'mesh/ix2_bc': 'periodic', 'mesh/ox2_bc': 'periodic',
           'rad_vet/advect_face': 'hydro', 'time/nlim': 6}
    out, ab = {'warnings': 0, 'files': 0}, {}
    for tag, deck, o in (
            ('sp', 'shell_sp.athinput', dict(LZ_KEYS, **dict(fc, **sp))),
            ('cs', 'shell_cs.athinput', dict(LZ_KEYS, **dict(fc, **{
                'rad_vet/floorcap_rho': 1.0, 'rad_vet/floorcap_v': 0.05,
                'time/nlim': 4}))),
            ('pay', 'shell_sp.athinput', dict(pay, **sp)),
            ('blk', 'shell_sp.athinput', blk)):
        a = c.run(deck, tag + '1', o, timeout=600)
        if tag == 'blk':
            o = dict(o, **{'meshblock/nx2': 8, 'meshblock/nx3': 8})
        ab[tag] = a, c.run(deck, tag + '2', o, ranks=2, timeout=600)
    for tag, (a, b) in ab.items():
        n, out['maxdiff_' + tag], _ = vett.compare_dirs(a, b)
        out['files'] += n
        log = open(os.path.join(b, 'run.log'), errors='replace').read()
        out['warnings'] += vett.warnings(log)
    return out


def t_large_step(c):
    """the closed rotating scattering shell of conservation_sp, c dt/dx ~ 200
    (implicit_cfl 226.9, 32 x 8 x 8 cells), to t = 60: the gas the radiation pushes must
    be that of the refined grid / smaller step (KE_r 8.0e-4, min rho 96 on 128 cells or
    dt/2, dt-converged; the momentum a face flux gives the gas over one long step).  KE_r:
    kinetic energy of v_r; rho_min: the smallest density of the last dump (start 100);
    dEgas: the gas's energy change (from the work of the radiation force) relative to its
    start."""
    d = c.run('shell_sp.athinput', 'run', {'time/nlim': 100000, 'time/tlim': 60.0,
                                           'output1/dt': -1, 'output2/dt': 60.0})
    lab, h = vett.read_hst(os.path.join(d, 'sp.hydro.hst'))
    e = h[:, lab.index('tot-E')]
    m = vett.last_bin(d, 'hydro_u')
    return {'KE_r': float(h[-1, lab.index('1-KE')]), 'rho_min': float(m['dens'].min()),
            'dEgas': float((e[-1] - e[0])/e[0])}


def t_floor_dt(c):
    """hydro/dt_floor_courant = 0.6 on the rotating shell with floor gas (floorcap_rho =
    100, the cells that thin below the IC density, as floorcap_spin): floor gas takes dt
    <= C / sum_d (|v_d| + c_d)/h_d instead of cfl_number per direction.  dt_gain: mean dt
    with the key over dt without it (reported); energy as conservation_sp; restart (8 + 8)
    and a forced dt_retry with the key bitwise."""
    fc = dict(LZ_FC, **{'rad_vet/floorcap_rho': 100.0, 'hydro/dt_floor_courant': 0.6})
    on = c.run('shell_sp.athinput', 'on', dict(fc, **{'time/nlim': 16}))
    off = c.run('shell_sp.athinput', 'off', dict(
        fc, **{'time/nlim': 16, 'hydro/dt_floor_courant': 0.0}))
    dt = [hst_col(os.path.join(d, 'sp.user.hst'), 'dt')[1:] for d in (on, off)]
    out = dict(dE=am_budget(on, 'sp')['dE'], dt_gain=float(np.mean(dt[0])/np.mean(dt[1])))
    out['restart_maxdiff'] = restart_pair(c, 'shell_sp.athinput', 16, 8, fc)['maxdiff']
    o = dict(fc, **{'time/nlim': 16, 'time/dt_retry': 'true'})
    a = c.run('shell_sp.athinput', 'r_straight', o)
    b = c.run('shell_sp.athinput', 'r_retry1',
              dict(o, **{'time/dt_retry_force_cycle': 4, 'time/dt_retry_force_fac': 1.0}))
    out['retry_maxdiff'] = vett.compare_dirs(a, b)[1]
    out['warnings'] = warn(*[os.path.join(c.dir, t) for t in
                             ('on', 'r_straight', 'r_retry1')])
    return out


def t_floorcap_spin(c):
    """the floor-gas cap with floorcap_lz = false and the conservation_lz keys: the cap
    scales the whole velocity and books the L_z it removes in the L_z ledger (no L_z to
    other gas).  floorcap_rho = gas_rho (sp 100, cs 1), so the cells that thin
    below the IC density are floor gas, capped below the shells' speeds (sp 5e-3, cs 0.05:
    a cap of the cs shell's 0.3 at 5e-3 puts so much kinetic energy into E that the first
    stage solve fails).  dE, dM and dLz (with the ledger) at round-off on both meshes;
    dLz_gr (without the ledger) reported only; n_v > 0 capped cells; restart (8 + 8) and
    a forced dt_retry bitwise; 1 vs 1 x 2 MeshBlocks in tile mode bitwise."""
    fc = dict(LZ_FC, **{'rad_vet/floorcap_rho': 100.0, 'rad_vet/floorcap_lz': 'false',
                        'rad_vet/floorcap_report': 1})
    sp = dict(LZ_KEYS, **fc)
    d = c.run('shell_sp.athinput', 'sp', dict(sp, **{'time/nlim': 40}))
    out = {'sp_' + k: v for k, v in am_budget(d, 'sp').items()}
    n = re.findall(r'floorcap cycle \d+ \(cumulative, all calls\): n_v (\S+)',
                   open(os.path.join(d, 'run.log')).read())
    out['n_v'] = float(n[-1]) if n else 0.0
    out.update({'cs_' + k: v for k, v in
                am_budget(c.run('shell_cs.athinput', 'cs',
                                dict(LZ_KEYS, **dict(fc, **{
                                    'time/nlim': 12, 'rad_vet/floorcap_rho': 1.0,
                                    'rad_vet/floorcap_v': 0.05}))),
                          'cs').items()})
    out['restart_maxdiff'] = restart_pair(c, 'shell_sp.athinput', 16, 8, sp)['maxdiff']
    o = dict(sp, **{'time/nlim': 16, 'time/dt_retry': 'true'})
    a = c.run('shell_sp.athinput', 'r_straight', o)
    b = c.run('shell_sp.athinput', 'r_retry1',
              dict(o, **{'time/dt_retry_force_cycle': 4, 'time/dt_retry_force_fac': 1.0}))
    out['retry_maxdiff'] = vett.compare_dirs(a, b)[1]
    o = dict(sp, **{'time/nlim': 8, 'mesh/nghost': 3, 'mesh/nx2': 16, 'mesh/nx3': 16,
                    'mesh/layout_invariant_mode': 'tile', 'mesh/layout_tile': 8,
                    'meshblock/nx2': 16, 'meshblock/nx3': 16})
    a = c.run('shell_sp.athinput', 'mb1', o)
    b = c.run('shell_sp.athinput', 'mb1x2', dict(o, **{'meshblock/nx3': 8}))
    out['layout_maxdiff'] = vett.compare_dirs(a, b)[1]
    out['warnings'] = warn(*[os.path.join(c.dir, t) for t in
                             ('sp', 'cs', 'r_straight', 'r_retry1', 'mb1', 'mb1x2')])
    return out


# ---------------------------------------------------------------------------------------
# merged lateral cells (hydro/merge_lat_rc)

MERGE_RAND = {'problem/pert_rand': 6, 'problem/v_rand': 0.5, 'problem/cs2': 1e-2,
              'problem/gm': 0.0, 'hydro/dfloor': 1e-12, 'hydro/pfloor': 1e-16}


def mlat(d):
    """the MLATDIAG rows of a run (columns by name)"""
    rx = (r'MLATDIAG \S+ cyc (\d+) t (\S+) dt (\S+) M (\S+) E (\S+) P (\S+) (\S+) (\S+) '
          r'L (\S+) (\S+) (\S+) nfb (\d+) chk (\S+) (\S+) (\S+) (\S+) (\S+) amin (\S+) '
          r'Pabs (\S+) Labs (\S+)')
    a = np.array(re.findall(rx, open(os.path.join(d, 'run.log')).read()), dtype=float)
    return dict(zip('cyc t dt M E Px Py Pz Lx Ly Lz nfb cM cE cPr cP cL amin Pabs '
                    'Labs'.split(),
                    a.T))


def t_merge_lat(c):
    """merged lateral groups (f = 4, 2) with hydro/merge_lat_mom = radial.  On sp and cs:
    cell noise (density 1e6, supersonic velocities), 200 / 100 cycles: M and L_z drifts
    (over M, sum V r |m|), and the largest change of any group's M, E, sum V m_r, L in one
    average (chk); the same with a milder noise whose floors do not act: E drift; a radial
    flow (spherical symmetry): largest lateral velocity.  rigid_*: the old operator on the
    noise (it drops the rotation of nfb groups, L_z drifts: the deck exercises it).
    sp noise: restart 60 = 30 + 30 and 1 vs 2 x 2 MeshBlocks bitwise.  rad: the rotating
    radiating shell merged (am_budget), restart, a forced dt_retry (factor 1; retries, the
    retries it took: dt_retry runs only with rad_vet) bitwise."""
    out = {}
    for g, n in (('sp', 200), ('cs', 100)):
        dk, o = 'merge_%s.athinput' % g, dict(MERGE_RAND, **{'time/nlim': n})
        m = mlat(c.run(dk, g, o))
        out[g + '_dM'] = rel_drift(m['M'])
        out[g + '_dLz'] = float(np.abs(m['Lz'] - m['Lz'][0]).max()/m['Labs'][0])
        out[g + '_chk'] = max(m[k][-1] for k in ('cM', 'cE', 'cPr', 'cL'))
        out[g + '_amin'] = float(m['amin'].min())
        m = mlat(c.run(dk, g + '_mild', {'time/nlim': n//2, 'problem/gm': 0.0,
                                         'problem/pert_rand': 2, 'problem/v_rand': 0.3}))
        out[g + '_dE'] = rel_drift(m['E'])
        d = c.run(dk, g + '_vr', {'time/nlim': 40, 'problem/gm': 0.0, 'problem/rot': 0.0,
                                  'problem/vr': 0.3})
        out[g + '_vlat'] = max(float(np.abs(b[v]).max()) for _, b in
                               vett.read_blocks(vett.bins(d, 'hydro_w')[-1])
                               for v in ('vely', 'velz'))
        m = mlat(c.run(dk, g + '_rigid', dict(o, **{'hydro/merge_lat_mom': 'rigid'})))
        out[g + '_rigid_dLz'] = float(np.abs(m['Lz'] - m['Lz'][0]).max()/m['Labs'][0])
    dk = 'merge_sp.athinput'
    out['restart_maxdiff'] = restart_pair(c, dk, 60, 30, MERGE_RAND)['maxdiff']
    o = dict(MERGE_RAND, **{'time/nlim': 30, 'time/dt_retry': 'true'})
    a = c.run(dk, 'r_straight', o)
    b = c.run(dk, 'mb2x2', dict(o, **{'meshblock/nx2': 8, 'meshblock/nx3': 8}))
    out['layout_maxdiff'] = max(vett._bin_diff(x, y)[0]
                                for x, y in vett.pairs(vett.bins(a), vett.bins(b)))
    o = {'mesh/nghost': 3, 'hydro/merge_lat_rc': '2.2,3.5', 'hydro/merge_lat_f': '4,2',
         'hydro/merge_lat_mom': 'radial', 'hydro/merge_lat_one': 'true',
         'time/nlim': 16, 'problem/gas_rot': 2e-2,
         'time/dt_retry': 'true'}
    a = c.run('shell_sp.athinput', 'rad', o)
    out.update({'rad_' + k: v for k, v in am_budget(a, 'sp').items()})
    b = c.run('shell_sp.athinput', 'rad_retry1', dict(o, **{
        'time/dt_retry_force_cycle': 4, 'time/dt_retry_force_fac': 1.0}))
    out['retry_maxdiff'] = vett.compare_dirs(a, b)[1]   # (dt_retry: wired with rad_vet)
    out['retries'] = int(re.findall(r'dt_retry: \d+ checkpoints \(.*?\), (\d+) retries',
                                    open(os.path.join(b, 'run.log')).read())[-1])
    c.dir = os.path.join(c.dir, 'rad_rst')
    out['rad_restart_maxdiff'] = restart_pair(c, 'shell_sp.athinput', 16, 8, o)['maxdiff']
    return out

# ---------------------------------------------------------------------------------------
# restart and dt_retry: bitwise


def straight_keys(over, n, nr):
    """the keys of restart_pair's straight run: n cycles, a restart file every nr"""
    return dict(over, **{'time/nlim': n, 'output9/file_type': 'rst',
                         'output9/dcycle': nr})


def restart_pair(c, deck, n, nr, over=None, ranks=1, sub='', apart=False, straight=None,
                 longer=None, first=False):
    """n cycles straight, which write a restart file at cycle nr, vs n - nr cycles from that
    file: largest difference of the dumps (sub: a prefix of the two run directories, for a
    second pair in one test).  One of the two runs writes restart files, the other none: what
    a file's writing changes shows.  apart: the file from a run of its own, of nr cycles,
    and the restarted run goes on writing, the straight one writes none.  straight: the
    directory of the straight run (straight_keys), made before with others at once; longer:
    its keys where it is another test's run, which goes on past cycle n (a dump at n);
    first: from the file of cycle 0 instead, written before the first solve."""
    o = dict(over or {})
    w = {'output9/file_type': 'rst', 'output9/dcycle': nr}
    # (a pair before it: a restarted run adds to .hst)
    for q in ('straight', 'half', 'restarted')[bool(straight):]:
        if os.path.exists(os.path.join(c.top, sub + q)):
            shutil.rmtree(os.path.join(c.dir, sub + q))
    a = straight or c.run(deck, sub + 'straight', longer or dict(
        o, **{'time/nlim': n}, **({} if apart else w)), ranks=ranks)
    h = c.run(deck, sub + 'half', dict(o, **{'time/nlim': nr}, **w),
              ranks=ranks) if apart else a

    def rest():
        b = c.run('', sub + 'restarted', {'time/nlim': n, 'output9/dcycle':
                                          nr if apart else 1000000}, ranks=ranks,
                  restart=os.path.abspath(vett.glob_rst(h)[0 if first else 1]))
        nf, mx, _ = vett.compare_now(a, b, last_only=True, on=bool(longer))
        for f in vett.glob_rst(h) + vett.glob_rst(b):
            os.remove(f)
        return dict(files=nf, maxdiff=mx)
    return pool.later(rest)


def t_layer_rays(c):
    """rays on a layered mesh (layer_f 1:2:1, the slab across both 1:2 interfaces): the
    well-balanced scattering envelope (rhse_cart, extrap1) on 4 ranks, 40 cycles straight
    vs 20 + a restart bitwise (maxdiff: no lagged ray state across an interface), no
    CLEAN WARNING."""
    o = {'hydro/wellbalance_static': 'false', 'hydro/wellbalance_static_reconst': 'false',
         'hydro/wellbalance_dynamic': 'true', 'hydro/wb_x1': 'true',
         'hydro/wb_dirs': 'all', 'hydro/wb_option': 'isothermal',
         'rad_vet/force_reference': 'wb_level',
         'rad_vet/implicit_bc_x1min': 'flux', 'rad_vet/implicit_flux_x1min': 0.024,
         'mesh/use_grid_stretch_r': 'false', 'mesh/nx2': 8, 'mesh/x2max': 0.5,
         'meshblock/nx2': 4, 'meshblock/nx1': 12, 'mesh/layout_tile': 4,
         'mesh/layout_tile_x1': 0, 'hydro/dfloor_flux_limit': 'false',
         'mesh/layer_f': '1:2:1',
         'mesh/layer_x1': '1.25:1.75'}
    out = restart_pair(c, 'rhse_cart.athinput', 40, 20, o, ranks=4)
    out['warnings'] = warn(*[os.path.join(c.dir, d) for d in ('straight', 'restarted')])
    return out


def t_layer_restart(c):
    """a coarser layer above a finer one (layer_f 1:2), gas in motion whose light differs from
    cell to cell: 8 cycles straight against 4 + a restart, bitwise.  The finer cells' top
    faces are no cell's low face there, so their light has its own place in the restart
    file.  sp and cs: the rotating shell; cart: gas of unequal density and speed blown
    through the interface."""
    lay = {'mesh/nx2': 16, 'mesh/layer_f': '1:2'}
    x1 = [{'meshblock/nx1': n, 'mesh/layout_tile_x1': n} for n in (16, 8)]
    out, runs = {}, []
    for g, deck, o in (
            ('sp', 'shell_sp', dict(lay, **{
                'mesh/nx3': 16, 'mesh/layer_x1': 3.0, 'mesh/ix2_bc': 'periodic',
                'mesh/ox2_bc': 'periodic'}, **x1[0])),
            ('cs', 'shell_cs', dict(lay, **{'mesh/nx3': 16, 'mesh/layer_x1': 2.0},
                                    **x1[1])),
            ('cart', 'rad_diffusion', dict(lay, **{
                'mesh/nx1': 32, 'meshblock/nx2': 4, 'mesh/layer_x1': 0.5,
                'mesh/ix1_bc': 'outflow', 'mesh/ox1_bc': 'outflow',
                'rad_vet/implicit_bc_x1min': 'reflect',
                'rad_vet/implicit_bc_x1max': 'reflect', 'time/evolution': 'dynamic',
                'time/dt_fixed': 0.02, 'time/tlim': 100.0, 'hydro/rsolver': 'hllc',
                'rad_vet/gas_feedback': 'true', 'rad_vet/kappa_s': 10.0,
                'problem/pulse_bg': 0.1, 'problem/gas_vx': 0.05, 'problem/gas_lat': 0.5}, **x1[0]))):
        sub = copy.copy(c)
        sub.dir = os.path.join(c.dir, g)
        os.makedirs(sub.dir, exist_ok=True)
        out['restart_' + g] = restart_pair(sub, deck + '.athinput', 8, 4, o)['maxdiff']
        runs += [os.path.join(sub.dir, d) for d in ('straight', 'restarted')]
    return dict(out, warnings=warn(*runs))


def t_layer_spin(c, add=None):
    """star_small on the production BSG's layers (layer_f 2:1:2, rows 1:2:1, blocks of 64
    along x1; floor gas above the outer 2:1 interface), 4 ranks, 10 cycles: the largest
    |v_phi| of the first coarse row (i 192) over that of the rows two cells below and
    above it (v3_ratio; the cell F rows' force, no interface cell kicked); 5 cycles + a
    restart bitwise (maxdiff_restart); no CLEAN WARNING."""
    o = {'hydro/merge_lat_rc': None, 'hydro/merge_lat_f': None,
         'hydro/merge_lat_diag': None, 'hydro/merge_lat_one': None,
         'problem/star_ic_profile_seed_group': 'false',
         'mesh/layer_f': '2:1:2', 'mesh/layer_rows': '1:2:1',
         'mesh/layer_x1': '2.43495e12:4.52205e12', 'meshblock/nx1': 64,
         'meshblock/nx2': 4, 'meshblock/nx3': 4, 'mesh/layout_tile': 4,
         'mesh/layout_tile_x1': 64, 'time/nlim': 10, 'output2/dcycle': 5,
         'output3/dcycle': 5, **(add or {})}
    a = star_run(c, 'straight', o, ranks=4)
    r = star_run(c, 'restarted', dict(o, **{'time/nlim': 5, 'output9/file_type': 'rst',
                                            'output9/dcycle': 5}), ranks=4)
    rst = sorted(vett.glob_rst(r))[-1]
    for f in vett.bins(r) + vett.hsts(r):
        os.remove(f)
    star_run(c, 'restarted', {'time/nlim': 10}, ranks=4, restart=os.path.relpath(rst, r))
    for f in vett.glob_rst(r):
        os.remove(f)
    v = np.abs(vett.last_bin(a, 'hydro_w')['velz'])
    out = dict(v3_ratio=v[:, :, 192].max()/max(v[:, :, 190].max(), v[:, :, 194].max()),
               maxdiff_restart=vett.compare_dirs(a, r, last_only=True)[1],
               warnings=warn(a, r))
    return out


def t_ray_start(c):
    """lines that start a step without a stored light: it must be the steady light of the
    present state.  Every run with dbg_poison = nan, which fills an old light no build has
    made; star_small on layer_spin's layers, 2 cycles + a restart to 4.  From a restart
    written by a run with steady light, which holds none (walk_*): poisoned against not
    (diff_poison), 1 rank against 4
    (diff_ranks), a forced retry of the first step against none (diff_retry).  From one
    written by the lines: continued with the same lines (diff_same, no note, as the fresh
    start, diff_fresh; another ray_cut_pad keeps the file's lines, diff_pad), and with
    another angle; from the steady run's with another ray cut (finite: all runs).
    notes: the runs whose number of notes is not what it should be.  dE_start: E after the
    step that starts without light, the steady run's restart, against the run with stored
    light, relative to the row's largest, for information.  With a pool the first three are
    one run (NaN, 1 rank, a retry), and diff_pad's is diff_same's too: each alone where they
    differ (geotests.together)."""
    o = {'hydro/merge_lat_rc': None, 'hydro/merge_lat_f': None,
         'hydro/merge_lat_diag': None, 'hydro/merge_lat_one': None,
         'problem/star_ic_profile_seed_group': 'false',
         'mesh/layer_f': '2:1:2', 'mesh/layer_rows': '1:2:1',
         'mesh/layer_x1': '2.43495e12:4.52205e12', 'meshblock/nx1': 64,
         'meshblock/nx2': 4, 'meshblock/nx3': 4, 'mesh/layout_tile': 4,
         'mesh/layout_tile_x1': 64, 'output2/dcycle': 1, 'output3/dcycle': 1,
         'rad_vet/verbose': 1, 'time/nlim': 4}
    lc, nan = {'rad_vet/ray_lc_old': 3}, {'rad_vet/dbg_poison': 'nan'}
    wr = {'output9/file_type': 'rst', 'output9/dcycle': 2}
    w = star_run(c, 'walk', dict(o, **wr, **{'rad_vet/ray_lc_old': 0, 'time/nlim': 2}),
                 ranks=4)
    t = s0 = star_run(c, 'straight0', dict(o, **wr, **lc), ranks=4)
    s = star_run(c, 'straight', dict(o, **lc, **nan), ranks=4)
    bad, notes = 0, {s0: 0, s: 0}

    def go(sub, src, over, note, ranks=4):
        nonlocal bad
        d = os.path.join(c.top, sub)
        os.makedirs(d, exist_ok=True)
        f = vett.glob_rst(src)[1]   # (the start, cycle 2)
        try:
            d = star_run(c, sub, dict({'time/nlim': 4, 'output9/dt': 1.0e30,
                                       'output9/dcycle': 0}, **lc, **over),
                         ranks=ranks, restart=os.path.relpath(f, d))
        except RuntimeError:   # (a run stopped by the poison)
            bad += 1
        notes[d] = note
        return d

    a0 = go('walk_plain', w, {}, 1)
    fail = {'time/dt_retry_force_cycle': 2, 'time/dt_retry_force_fac': 1.0}
    pooled = 'VETT_POOL' in os.environ
    if pooled:
        a = a1 = r1 = go('walk_all', w, dict(nan, **fail), None, ranks=1)
    else:
        a, a1 = go('walk_nan', w, nan, 1), go('walk_np1', w, nan, 1, ranks=1)
        r1 = go('walk_retry', w, dict(nan, **fail), None)
        b = go('same', t, nan, 0)
    p = go('pad', t, dict(nan, **{'rad_vet/ray_cut_pad': 8}), 0)
    e = [p, go('angle', t, dict(nan, **{'rad_vet/ray_lc_ang': 0.2}), 1),
         go('cut', w, dict(nan, **{'rad_vet/ray_cut_thick': 30.0}), 1)]
    for d in notes:   # (with a pool a stopped run tells it here)
        try:
            os.fspath(d)
        except RuntimeError:
            bad += 1
    n = 0
    for d, k in notes.items():
        log = open(os.path.join(d, 'run.log')).read()
        m = log.count("no stored light at this step's start")
        n += (m != k) if k is not None else (m < 1)
    for d in [a0, a, a1, r1, s] + ([] if pooled else [b]) + e:
        try:
            bad += not all(np.isfinite(vett.read_hst(h)[1]).all() for h in vett.hsts(d))
            bad += not (np.isfinite(vett.last_bin(d, 'vet')['vet_e']).all())
        except (OSError, ValueError, IndexError, RuntimeError):
            bad += 1
    df = lambda x, y, q=True: vett.compare_dirs(x, y, last_only=q)[1]  # noqa: E731
    out = dict(finite=int(bad == 0), nbad=bad, notes=n, diff_fresh=df(s0, s, False),
               diff_pad=df(s, p))

    def walks(c):
        def at(sub, src, over, ranks=4):
            return star_run(c, sub, dict({'time/nlim': 4, 'output9/dt': 1.0e30,
                                          'output9/dcycle': 0}, **lc, **over), ranks=ranks,
                            restart=os.path.abspath(vett.glob_rst(src)[1]))
        if not pooled:
            return dict(diff_poison=df(a0, a), diff_ranks=df(a, a1), diff_retry=df(a, r1),
                        diff_same=df(s, b))
        x = at('walk_nan', w, nan)
        return dict(diff_poison=df(a0, x), diff_ranks=df(x, at('walk_np1', w, nan, 1)),
                    diff_retry=df(x, at('walk_retry', w, dict(nan, **fail))),
                    diff_same=df(s, at('same', t, nan)))
    out.update(geotests.together(c, ['diff_poison', 'diff_ranks', 'diff_retry', 'diff_same'],
                                 lambda: [(a, a0, True), (p, s, True)], walks))
    try:
        x, y = [vett.bins(d, 'vet') for d in (a, s)]
        x, y = [vett.read_bin(q)['vet_e'] for q in (x[0], y[3])]   # (cycle 3)
        out['dE_start'] = float((np.abs(x - y)/
                                 np.abs(y).max((0, 1), keepdims=True)).max())
    except Exception as err:   # (for information)
        out['dE_start'] = repr(err)[:60]
    return out


def t_layer_limits(c):
    """the positivity limiters WbFct (w_) and Time2FaceFct (t_) on 50 draws of random face
    energy fluxes (vet_test = limiter; 3-D spherical, layer_f 2:1:2 and 1:2:1), every cell
    above its floor without them: the cells that end below it (below), the limited cells
    at the fine and the coarse side of the 1:2 interfaces (limited: the smaller number),
    the energy made over that moved (made), 4 ranks vs 1 by the bits of every E (ranks).
    A slope in the fine ghosts of R, a coarse cell not looked at again after a fine
    neighbour's R fell, or only the net outflow of a coarse face: below > 0 for each."""
    o = {'problem/vet_test': 'limiter', 'time/nlim': 2, 'mesh/nx2': 16, 'mesh/nx3': 16,
         'meshblock/nx1': 12, 'meshblock/nx2': 4, 'meshblock/nx3': 4,
         'mesh/ix2_bc': 'periodic', 'mesh/ox2_bc': 'periodic', 'mesh/layout_tile_x1': 0,
         'mesh/layer_x1': '1.25:1.75', 'hydro/dfloor_flux_limit': 'false',
         'hydro/wellbalance_static': 'false', 'hydro/wellbalance_static_reconst': 'false'}
    out = dict(ranks=0)
    for lf in ('2:1:2', '1:2:1'):
        v = []
        for n in (1, 4):
            d = c.run('rhse_sp.athinput', 'f%s_np%d' % (lf.replace(':', ''), n),
                      dict(o, **{'mesh/layer_f': lf}), ranks=n)
            v.append(re.findall(r'LIMITER (\w).* below (\S+) (\S+) (\S+) limited (\S+) '
                                r'(\S+) .* made (\S+) bits (\S+)',
                                open(os.path.join(d, 'run.log')).read()))
        out['ranks'] += sum(a[7] != b[7] for a, b in zip(*v)) + (len(v[1]) != 2)
        for q in v[0]:
            k, x = q[0].lower() + '_', [float(y) for y in q[1:7]]
            out[k + 'below'] = out.get(k + 'below', 0) + sum(x[:3])
            out[k + 'limited'] = min(out.get(k + 'limited', 1e30), x[3], x[4])
            out[k + 'made'] = max(out.get(k + 'made', 0.0), abs(x[5]))
    return out


def t_advect_face(c):
    """advect_face = hydro.  An opaque, convectively unstable layer (rh_thick, 8 cells per
    wave): v1 of the wave at 2e4 s, rms over the cells 20 .. 79 of 96 (v_in) and that of
    the 10 wall cells over it (wall); linear theory, exact: 1.29e3 cm/s and 0.17; mean
    gives 0.96e3 and 0.002 (it stops the convection of the wall layer); x3: the wave along
    x3 against that along x2 at 5e3 s (largest difference over the largest v1; without the
    x3 slip 5e-5).  order_dt: order_stiff's last orders with the key (wrong stage-2
    weights of the slip: 1.8 and less).
    poison: the box with a forced dt_retry (factor 1) and NaN in the key's two arrays
    after the put-back, against the straight run (maxdiff_retry).  fofc: the shell of
    layout_sp with first-order faces (fo_fofc > 0), 1 against 2 MeshBlocks, its energy and
    L_z drifts, and its F_r against mean's (key_fofc, stored on the overlap ray foot:
    0.00756 on c6-batch1; corners 0.0106; with a slip on those faces 1.5e-2).
    layer_spin with the key: v3_ratio, restart bitwise, no CLEAN WARNING."""
    key = {'rad_vet/advect_face': 'hydro'}
    x3 = {'mesh/nx2': 4, 'meshblock/nx2': 4, 'mesh/x2max': 5.38e9, 'mesh/nx3': 8,
          'meshblock/nx3': 8, 'mesh/x3max': 1.076e10}
    sh = {'time/nlim': 8, 'time/dt_retry': 'true', 'output2/dt': 0, 'output2/dcycle': 8}
    po = {'time/dt_retry_views': 'all', 'time/dt_retry_force_cycle': 4,
          'time/dt_retry_force_fac': 1.0, 'time/dt_retry_poison': 2,
          'time/dt_retry_poison_match': 'cln_slip,rhof'}
    fo = {'mesh/nx3': 16, 'meshblock/nx3': 16, 'time/nlim': 8, 'hydro/dfloor': 99.9,
          'hydro/dfloor_flux_limit': 'false', 'hydro/fofc': 'true',
          'hydro/dfloor_keep_velocity': 'false', 'output9/file_type': 'log',
          'output9/dcycle': 2}
    bx, sp = 'rh_thick.athinput', 'shell_sp.athinput'
    t5 = dict(key, **{'time/tlim': 5e3})
    t5.update(FEW)
    arms = [(bx, 'box', dict(key, **FEW, **{'time/cfl_number': 0.5}), {}),
                (bx, 'box_x3', dict(x3, **t5), {}),
                (bx, 'straight0', dict(sh, **key), {}),
                (bx, 'poison', dict(sh, **dict(po, **key)), {}),
                (sp, 'fofc1', dict(fo, **key), {}),
                (sp, 'fofc2', dict(fo, **dict(key, **{'meshblock/nx3': 8})), {}),
                (bx, 'box_x2', t5, {}),
                (sp, 'fofc_mean', dict(fo, **{'rad_vet/advect_face': 'mean'}), {})]
    out, o, d = c.par(lambda c: t_layer_spin(c, key), lambda c: t_order_stiff(c, key),
                      lambda c: c.runs(arms, c.jobs))
    out.update(box_wave(d[0], 'hydro_w'))
    v2, v3 = [vett.last_bin(d[i], 'hydro_w')['velx'] for i in (6, 1)]
    vh, vm = [vett.last_bin(d[i], 'vet')['vet_f1'] for i in (4, 7)]
    out['x3'] = float(np.abs(v3[:, 0] - v2[0]).max()/np.abs(v2).max())
    out['key_fofc'] = float(np.abs(vh - vm).max()/np.abs(vm).max())
    out['order_dt'] = float(min(o['order_E'][-1], o['order_v'][-1]))
    out['maxdiff_retry'] = vett.compare_dirs(d[2], d[3], last_only=True)[1]
    out['maxdiff_fofc'] = vett.compare_dirs(d[4], d[5], last_only=True)[1]
    out.update({k + '_fofc': v for k, v in am_budget(d[5], 'sp').items() if k in
                ('dE', 'dLz')})
    out['fo_fofc'] = fofc_cells(d[5])
    return out


def cs_turn(c, deck, tag, over, b='hydro', w='hydro_u'):
    """a uniform opaque gas (gamma 4/3, in equilibrium) turns rigidly about (1, 2, 3) on
    the cubed sphere for one cycle: the largest change of ln E - 4/3 ln rho per angle
    turned, middle half of the shell, in the cells at seams (seam) and in the others
    (inside)"""
    d = c.run(deck, tag, cs_turn_keys(over, b))
    return (d,) + cs_turned(d, w)


def cs_turn_keys(over, b='hydro'):
    """cs_turn's run on shell_cs.athinput"""
    return dict({
        'mesh/nx1': 32, 'mesh/nx2': 16, 'mesh/nx3': 16, 'meshblock/nx1': 32,
        'meshblock/nx2': 16, 'meshblock/nx3': 16, 'time/nlim': 1,
        'rad_vet/kappa_p': 1000.0,
        b + '/gamma': 4.0/3.0, 'problem/gas_teq': 'true', 'problem/e_amp': 0.0,
        'problem/lat_amp': 0.0, 'problem/rho_lat_amp': 0.0, 'problem/gas_vr': 0.0,
        'problem/gas_rot': 1e-3, 'problem/gas_rot_axis': '1,2,3'}, **over)


def cs_turned(d, w='hydro_u'):
    """cs_turn's seam and inside of run d"""
    s = [np.stack([np.log(v[1]['vet_e']) - 4.0/3.0*np.log(h[1]['dens']) for h, v in
                   zip(*[vett.read_blocks(vett.bins(d, q)[i]) for q in
                         (w, 'vet')])])[..., 8:24] for i in (0, -1)]
    s = (s[1] - s[0])/(1e-3*vett.last_bin(d, 'vet')['time'])
    s = np.abs(s - s.mean((0, 1, 2)))
    i = s[:, 1:-1, 1:-1].max()
    s[:, 1:-1, 1:-1] = 0.0
    return float(s.max()), float(i)


CS_SYM = {'time/nlim': 1, 'problem/gas_rot_axis': '1,1,0', 'problem/lat_axis': 'edge'}


def half_turn(d, mhd=False):
    """CS_SYM: the largest difference of E (16^2 cells per panel, 1 MeshBlock each) from
    itself after half a turn about (1, 1, 0), which swaps panels; mhd: also of the
    density, the total energy and B^2 (over its largest value)"""
    y, x = np.meshgrid(*[np.tan(np.pi/4.0*((np.arange(16) + 0.5)/8.0 - 1.0))]*2,
                       indexing='ij')
    n = np.stack([np.tensordot((x, y, np.ones_like(x)), np.array(CS_FRAME[p], float),
                               (0, 0)) for p in range(6)])
    n = (n/np.sqrt((n**2).sum(-1, keepdims=True))).reshape(-1, 3)
    i = (n @ (n[:, [1, 0, 2]]*[1, 1, -1]).T).argmax(0)
    def cells(w, *q):
        b = [x[1] for x in vett.read_blocks(vett.bins(d, w)[-1])]
        return [np.stack([x[v] for x in b]).reshape(len(n), -1) for v in q]
    e, u = cells('vet', 'vet_e'), []
    if mhd:
        r, t, *u = cells('mhd_u_bcc', 'dens', 'ener', 'bcc1', 'bcc2', 'bcc3')
        e, u = e + [r, t], [sum(x*x for x in u)]
    return float(max([np.abs(x/x[i] - 1.0).max() for x in e] +
                     [np.abs(x - x[i]).max()/x.max() for x in u]))


def t_advect_face_cs(c):
    """advect_face = hydro across the cubed sphere's seams.  Uniform opaque gas (gamma
    4/3, in equilibrium) turns rigidly about (1, 2, 3) for one cycle: E and the mass see
    the same divergence, so ln E - 4/3 ln rho stays uniform.  Its largest change per angle
    turned, middle half of the shell, in the cells at seams (seam; mean: 0.13, its
    velocity at a seam face is first order) and in the others (inside).  fofc: a shell
    with first-order faces (fo_fofc > 0), 1 against 2 x 2 MeshBlocks per panel, its energy
    and L_z drifts. sym: FOFC marks some seam faces on one panel only; one cycle of that
    shell, all of it about (1, 1, 0), against itself after half a turn about that axis,
    which swaps panels: the largest difference of E (mean 6e-4; two slips at such a face
    2.9e-2, the lower panel's on both sides 2.1e-2).  scal: fofc1 with 10 scalars is the
    same gas (their fluxes move the hydro's arrays in the scratch arena: no overlap with
    the solver's)."""
    key, m = {'rad_vet/advect_face': 'hydro'}, {'mesh/nx2': 16, 'mesh/nx3': 16}
    mb = {'meshblock/nx2': 16, 'meshblock/nx3': 16}
    fo = {'time/nlim': 6, 'hydro/fofc': 'true', 'hydro/dfloor': 0.9,
          'problem/gas_rot_axis': '1,2,3',
          'hydro/dfloor_flux_limit': 'true', 'output9/file_type': 'log',
          'output9/dcycle': 2}
    cs = 'shell_cs.athinput'
    t, *d = c.runs([(cs, 'turn', cs_turn_keys(key, 'hydro'), {}),
                    (cs, 'fofc1', dict(fo, **dict(key, **m, **mb)), {}),
                    (cs, 'fofc4', dict(fo, **dict(key, **m)), {}),
                    (cs, 'sym', dict(fo, **dict(key, **m, **mb, **CS_SYM)), {}),
                    (cs, 'scal', dict(fo, **dict(key, **m, **mb, **{
                        'hydro/nscalars': 10})), {})])
    seam, inside = cs_turned(t)
    a, b = [[np.stack([q[1][v] for q in vett.read_blocks(vett.bins(x, w)[-1])])
             for w, v in (('hydro_u', 'dens'), ('hydro_u', 'ener'), ('vet', 'vet_e'))]
            for x in (d[0], d[3])]
    out = dict(seam=seam, inside=inside, sym=half_turn(d[2]),
               maxdiff_scal=max(float(np.abs(p/q - 1.0).max()) for p, q in zip(a, b)),
               maxdiff_fofc=vett.compare_dirs(d[0], d[1], last_only=True)[1])
    out.update({k + '_fofc': v for k, v in am_budget(d[1], 'cs').items() if k in
                ('dE', 'dLz')})
    lg = [open(os.path.join(x, 'run.log')).read() for x in (t, *d)]
    out['fo_fofc'] = float(re.findall(r'FOFC first-order cell-stages=(\S+)', lg[2])[-1])
    out['warnings'] = sum(vett.warnings(x) for x in lg)
    return out


def t_layer_face(c):
    """advect_face = hydro at a 2:1 layer interface: E moves with the velocity of the mass
    flux there too.  Opaque scattering gas (gamma 4/3), rho and v_1 both 1 + sin(x2)/2 at
    uniform pressure and E, blown from the fine into the coarse layer for one step: upwind
    of the interface ln E - 4/3 ln rho stays.  dS (fine layer below), dS_up (above): its
    largest change in the last fine cell less that two cells before, over 4/3 v dt/dx
    (ghosts of m over ghosts of rho in the slip, of v in the solve: 1.3e-2).  6 cycles of
    it on 1, 2 and 4 ranks, restart (3 + 3) and a forced dt_retry with factor 1: bitwise.
    shell: a rotating layered shell with first-order faces (fo_fofc > 0), its energy, mass
    and L_z drifts."""
    key = {'rad_vet/advect_face': 'hydro'}
    o = {'mesh/nx1': 32, 'meshblock/nx1': 16, 'mesh/nx2': 16, 'meshblock/nx2': 4,
         'mesh/layer_f': '1:2', 'mesh/layer_x1': 0.5, 'mesh/layout_tile_x1': 16,
         'mesh/ix1_bc': 'outflow', 'mesh/ox1_bc': 'outflow',
         'rad_vet/implicit_bc_x1min': 'reflect', 'rad_vet/implicit_bc_x1max': 'reflect',
         'time/evolution': 'dynamic', 'time/dt_fixed': 1.0, 'time/tlim': 100.0,
         'hydro/rsolver': 'hllc', 'hydro/gamma': 4.0/3.0, 'rad_vet/gas_feedback': 'true',
         'rad_vet/kappa_s': 1e10, 'rad_vet/e_floor': 1e-40,
         'problem/pulse_amp': 0.0, 'problem/pulse_bg': 1e-14,
         'problem/gas_vx': 1e-4, 'problem/gas_lat': 0.5, 'problem/gas_eint': 1e-8, **key}
    dk, rr = 'rad_diffusion.athinput', dict(
        o, **{'time/nlim': 6, 'time/dt_retry': 'true'})
    sh = {'mesh/nx1': 32, 'meshblock/nx1': 16, 'mesh/nx2': 16, 'mesh/nx3': 16,
          'mesh/layer_f': '2:1', 'mesh/layer_x1': 3.0, 'mesh/layout_tile_x1': 16,
          'mesh/ix2_bc': 'periodic', 'mesh/ox2_bc': 'periodic',
          'time/nlim': 12, 'hydro/fofc': 'true', 'hydro/dfloor': 99.9,
          'output9/file_type': 'log', 'output9/dcycle': 2, **key}
    d = c.runs([(dk, 'step', dict(o, **{'time/nlim': 1}), {}), (dk, 'r1', rr, {}),
                (dk, 'r2', rr, {'ranks': 2}), (dk, 'r4', rr, {'ranks': 4}),
                (dk, 'retry', dict(rr, **{'time/dt_retry_force_cycle': 4,
                                          'time/dt_retry_force_fac': 1.0}), {}),
                ('shell_sp.athinput', 'shell', sh, {'ranks': 2}),
                (dk, 'up', dict(o, **{'time/nlim': 1, 'mesh/layer_f': '2:1',
                                      'problem/gas_vx': -1e-4}), {})])

    def ds(d, fine, i, j):
        q = [[b[1][v] for b in vett.read_blocks(vett.bins(d, f)[n])[fine]] for f, v in
             (('vet', 'vet_e'), ('hydro_w', 'dens')) for n in (0, -1)]
        s = np.log(np.divide(q[1], q[0])) - 4.0/3.0*np.log(np.divide(q[3], q[2]))
        return float(np.abs(s[..., i] - s[..., j]).max()/(4.0/3.0*1e-4*32.0))
    out = am_budget(d[5], 'sp')
    out.pop('dLz_gr')
    out.update(dS=ds(d[0], slice(4), -1, -3), dS_up=ds(d[6], slice(-4, None), 0, 2),
               maxdiff_ranks=max(vett.compare_dirs(d[1], x)[1] for x in d[2:4]),
               maxdiff_retry=vett.compare_dirs(d[1], d[4], last_only=True)[1],
               maxdiff_restart=restart_pair(c, dk, 6, 3, rr)['maxdiff'])
    return dict(out, fo_fofc=fofc_cells(d[5]), warnings=warn(*d))


def t_x1_step(c):
    """2:1 steps of dr (as the BSG's) in an opaque isentropic layer (rh_thick, gamma 4/3:
    gas and radiation on one adiabat; rh_balance: at rest on the grid, else a sound pulse
    from the floor crosses the steps), moved by xi = v1 t << dr: K = (p + E/3)/rho^(4/3)
    stays uniform.  dK: the x2 wave of ln K per xi rho g/(p + E/3), summed over dr around
    the steps; its order from 48 to 96 cells; step: its largest value in the cells at the
    steps.  (The plain mean of the cells' E at the step faces: order 1.0, step 0.15.)
    kappa 533: the donor part of the faces must count against diffusion.
    Blind to an error of the column at rest alone, the same at every x2 (rh_balance)."""
    out, dK, w = {}, [], 0
    for n in (48, 96):
        o = {'mesh/nx1': n, 'meshblock/nx1': n, 'mesh/nx2': n//6, 'meshblock/nx2': n//6,
             'mesh/x2max': 6.72e10, 'mesh/use_grid_stretch_r_poly': 'true',
             'mesh/f_stretch_r_p_amp': -2.0/3.0, 'mesh/f_stretch_r_p_xa': 0.1875,
             'mesh/f_stretch_r_p_xb': 0.6875, 'mesh/f_stretch_r_p_w': 1e-12,
             'hydro/gamma': 4.0/3.0, 'problem/rh_seed': 1e4, 'time/tlim': 2e3,
             'problem/rh_balance': 'true',
             'rad_vet/advect_face': 'hydro', 'output3/file_type': 'bin',
             'output3/bin_double': 'true', 'output3/variable': 'vet', 'output3/dt': 2e3}
        o.update({'rad_vet/kappa_' + q: 533 for q in 'pef'})
        d = c.run('rh_thick.athinput', 'n%d' % n, o)
        h, e = vett.last_bin(d, 'hydro_w'), vett.last_bin(d, 'vet')
        P, r, dx = (h['eint'][0] + e['vet_e'][0])/3.0, h['dens'][0], np.diff(h['_x1f'])
        y = (np.arange(n//6) + 0.5)/(n//6)

        def wave(q):
            return 2.0*(q*np.cos(2.0*np.pi*y)[:, None]).mean(0)
        k = np.abs(wave(np.log(P/r**(4.0/3.0)))/(wave(h['velx'][0])*h['time']*9.49e3 *
                                                 (r/P).mean(0)))
        x, st = h['_x1v']/6.72e10, (3*n//16, 11*n//16)
        near = (np.abs(x - 0.25) < 0.1) | (np.abs(x - 7.0/12.0) < 0.1)
        dK.append(float((k*dx)[near].sum()/dx[near].sum()))
        out['step'] = max(float(k[i-1:i+1].max()) for i in st)
        w += warn(d)
    return dict(out, dK=dK[1], order=float(np.log2(dK[0]/dK[1])), warnings=w)


def box_wave(d, w, i=-1):
    """rh_thick: rms of the wave's v1 over the cells 20 .. 79 of 96, and that of the 10
    wall cells over it, in dump i"""
    v = vett.read_bin(vett.bins(d, w)[i])['velx'][0]
    y = (np.arange(v.shape[0]) + 0.5)/v.shape[0]
    a = 2.0*np.abs((v*np.exp(-2j*np.pi*y)[:, None]).mean(0))
    rms = [float(np.sqrt((x**2).mean())) for x in (a[20:80], a[:10])]
    return dict(v_in=rms[0], wall=rms[1]/rms[0])


def t_advect_face_mhd(c):
    """advect_face = hydro under <mhd>: advect_face's unstable box with HLLD and no field
    (v_in, wall); the closed shell of mhd_vet on 2:1:2 layers with HLLE (mhd_budgets); the
    cubed sphere: its closed shell (mhd_budgets) and, with HLLD, advect_face_cs's turning
    gas (seam, inside; no field: its start is not in exact equilibrium with one) and its
    half turn with an azimuthal field (sym)."""
    key = {'rad_vet/advect_face': 'hydro'}
    deck, cs = [os.path.join(c.dir, q + '.athinput') for q in ('mhd', 'mhd_cs')]
    for q, z, w in (('rh_thick', deck, '_w'), ('shell_cs', cs, '_u')):
        with open(os.path.join(DECKS, q + '.athinput')) as f, open(z, 'w') as g:
            g.write(f.read().replace('<hydro>', '<mhd>').replace('hllc', 'hlld').replace(
                'hydro' + w, 'mhd' + w + '_bcc'))
    b = dict(key, **{'mhd/rsolver': 'hlld', 'rad_vet/ray_lc_leaves': 0})
    out, (d, y, x) = mhd_budgets(c, (
        ('mhd_shell_cs.athinput', 'cs', key),
        ('mhd_shell_sp.athinput', 'sp', dict(key, **{
            'mhd/rsolver': 'hlle', 'mesh/layer_f': '2:1:2', 'mesh/layer_x1': '2.0:4.0',
            'mesh/ix2_bc': 'periodic', 'mesh/ox2_bc': 'periodic', 'mesh/layout_tile': 4,
            'mesh/layout_tile_x1': 8, 'meshblock/nx1': 8, 'meshblock/nx2': 4,
            'meshblock/nx3': 4, 'problem/gas_rot': 0.02, 'problem/gas_vth': 0.02}))), [
        (cs, 'turn', cs_turn_keys(b, 'mhd'), {}),
        (cs, 'sym', dict(b, **dict(CS_SYM, **{
            'problem/b_azi': 0.03, 'problem/b_azi_axis': '1,1,0',
            'mhd/fofc': 'true', 'mhd/dfloor': 0.9, 'mhd/dfloor_flux_limit': 'true',
            'mesh/nx2': 16, 'mesh/nx3': 16, 'meshblock/nx2': 16,
            'meshblock/nx3': 16})), {}),
        (deck, 'box', dict(key, **FEW, **{
            'rad_vet/ray_lc_leaves': 0, 'time/cfl_number': 0.5}), {})])
    seam, inside = cs_turned(d, 'mhd_u_bcc')
    out['warnings'] += warn(d) + warn(y)
    return dict(box_wave(x, 'mhd_w_bcc'), seam=seam, inside=inside, sym=half_turn(y),
                **out)


HYD_RS = ('llf', 'hlle', 'hllc', 'lhllc', 'roe', 'ausmpup')


def t_advect_face_all(c):
    """advect_face = hydro on every setup.
    rs: advect_face's unstable box with each non-relativistic hydro Riemann solver, the
    key against mean: v_in_<rs> (linear theory 1.29e3 cm/s; HLLC 1.29e3, mean 0.96e3).
    The gas is opaque (a cell of the box 2e3 depths and more, of the pulse 7 and more), so
    its light does not know the lines' directions: boxes and pulses take 8 lines (FEW;
    v_in to 5 digits, L1 to 3, those of 144).  The boxes of rk2 take cfl_number 0.5
    (v_in to 5 digits that at 0.3).
    What each box alone can see (one rsolver, one integrator a run):
      box_llf, box_hlle: the HLL mass flux, which diffuses density: E must ride on it and
        not on the donor's density; the wave is damped, a wrong face velocity feeds it.
      box_hllc, box_lhllc, box_roe, box_ausmpup: each solver's own mass flux function; a
        contact at rest has none, the wave's density steps move.
      box_mean_hllc, _lhllc, _roe: what the key changes for that solver (v_ratio >= 1.1);
        a run whose light rides on the cells' mean speed gives 1.  (llf, hlle, ausmpup:
        their ratio has no bound, so no mean run.)
      int_rk1, int_rk4, int_imex2, int_imex2+: that integrator's stage weights of the
        mass flux, against rk3's, at the deck's own time step (the offset is of the order
        of dt: the light is one backward-Euler solve a step with all but rk2).
      int_imex3: rk3's explicit stages: the same bits, asked at half the time.
      int_mean_rk3: that the key acts with rk3 at all (dv_mean).
    contact: layer_face's gas without layers, rho = 1 + sin(x2)/2 at uniform p and E,
    v_1 = 0 (static) or 1e-4 (1 + sin(x2)/2) (shear), 6 cycles: max |E/E_0 - 1| (dE_<rs>,
    dE_shear_<rs>): no velocity across the x2 faces, so none for E (an HLL flux's density
    diffusion over the donor's density: a slip ~ c_s drho/rho, 1e-6 and more).
    integ: the box with each other integrator against rk3 (dv_<int>: |v_in/v_in(rk3) - 1|;
    the key itself moves v_in by 11.6 %, dv_mean).  imex2, imex2+ and imex3 within 0.14 %.
    rk4: 4.7 % (open): at fixed dt 6, 3 and 1.5 s rk4 stays
    3.9 % (hydro) and 0.40 % (mean) off rk3, not shrinking, so the offset is there without
    the slip too; the slip's rk4 weights (2S register) reproduce exp(z) at fourth order.
    rk1: forward Euler, 46 %, bounded only.
    order: advect_pulse's moving pulse against the one at rest (L1) at 256 and 512 square
    cells, hllc and hlle: its order, at the end of the way (a quarter of the way: 1.4,
    the start's own error).  L1_exact_<rs>, order_exact_<rs>: [moving, rest] against the
    independent solver's pulse (advect_pulse) at 256 cells, and its order from 256 to 512.
    cs: advect_face_cs's turning gas without the shared seam flux (reconstruct ppm4: the
    seam flux is the panels' mean) and with HLLE: seam, inside.
    pol: the full spherical-polar shell (poles) with HLLE, 4 cycles: energy, mass and L_z
    drifts (times 2); 4 ranks, which write a restart file at cycle 2, bitwise to 1 rank,
    which writes none; 2 + 2 from that file bitwise to them; no CLEAN WARNING.
    nogas: rad_vet without <hydro> or <mhd> (rad_nogas): the default runs, as mean
    (maxdiff_nogas), and only a named hydro stops (nogas_fatal 1).
    43 small runs, --jobs at once: 2 minutes on 40 cores; one card runs them fastest one
    after the other (--jobs 1)."""
    key, mean = {'rad_vet/advect_face': 'hydro'}, {'rad_vet/advect_face': 'mean'}
    bx = 'rh_thick.athinput'
    ct = {'mesh/nx1': 32, 'meshblock/nx1': 32, 'mesh/nx2': 16, 'meshblock/nx2': 16,
          'time/evolution': 'dynamic', 'time/dt_fixed': 1.0, 'time/nlim': 6,
          'time/tlim': 100.0,
          'hydro/gamma': 4.0/3.0, 'hydro/reconstruct': 'plm',
          'rad_vet/gas_feedback': 'true', 'rad_vet/kappa_s': 1e10,
          'rad_vet/e_floor': 1e-40,
          'problem/pulse_amp': 0.0, 'problem/pulse_bg': 1e-14, 'problem/gas_lat': 0.5,
          'problem/gas_eint': 1e-8, **key}
    integ = ('rk1', 'rk3', 'rk4', 'imex2', 'imex2+', 'imex3')
    rat = ('hllc', 'lhllc', 'roe')
    half = dict(FEW, **{'time/cfl_number': 0.5})
    # (llf, hlle damp the wave: what is left needs solves far below it)
    sp = [(bx, 'box_' + r, dict(key, **half, **{'hydro/rsolver': r}, **(
        TIGHT if r in ('llf', 'hlle') else {})), {}) for r in HYD_RS]
    sp += [(bx, 'box_mean_' + r, dict(mean, **half, **{'hydro/rsolver': r}), {})
           for r in rat]
    sp += [('rad_diffusion.athinput', 'ct%s_%s' % (t, r), dict(ct, **{
        'hydro/rsolver': r, 'problem/gas_vx': v}), {}) for r in HYD_RS
        for t, v in (('', 0.0), ('_shear', 1e-4))]
    sp += [(bx, 'int_' + i, dict(key, **FEW, **{
        'time/integrator': i}, **({'time/tlim': 1.01e4} if i == 'imex3' else {})), {})
        for i in integ]
    sp += [(bx, 'int_mean_rk3', dict(mean, **FEW, **{'time/integrator': 'rk3'}), {})]
    # (square cells, as the deck: a narrow side sets a time step many times shorter and
    # every line crosses the box in thousands of short pieces)
    pul = [(r, n) for r in ('hllc', 'hlle') for n in (512, 256)]
    sp += [('rad_advect_pulse.athinput', 'pulse%s_%s_%d' % (t, r, n), dict(key, **FEW, **{
        'hydro/rsolver': r, 'mesh/nx1': n, 'meshblock/nx1': n,
        'mesh/x2min': -1024.0/n, 'mesh/x2max': 1024.0/n}, **v), {}) for r, n in pul
        for t, v in (('', {}), ('_rest', {'problem/pulse_v': 0.0}))]
    # (all lines: with ray_lc_ang 0.6 the error at the seams is 4 x larger; a panel a rank)
    sp += [('shell_cs.athinput', 'turn_ppm', cs_turn_keys(dict(key, **{
        'hydro/reconstruct': 'ppm4', 'mesh/nghost': 4})), {'ranks': 6}),
           ('shell_cs.athinput', 'turn_hlle', cs_turn_keys(dict(key, **{
               'hydro/rsolver': 'hlle'})), {'ranks': 6})]
    # (conservation and bits only: few lines)
    pol = {'mesh/x2min': 0.0, 'mesh/x2max': np.pi, 'mesh/ix2_bc': 'polar',
           'mesh/ox2_bc': 'polar', 'mesh/use_polar_boundary': 'true',
           'mesh/x3max': 2.0*np.pi, 'mesh/nx1': 16, 'mesh/nx2': 16, 'mesh/nx3': 32,
           'meshblock/nx1': 16, 'meshblock/nx2': 8, 'meshblock/nx3': 8, 'time/nlim': 4,
           'hydro/rsolver': 'hlle', 'rad_vet/ray_lc_leaves': 4, **key, **FEW_ALL}
    sp += [('shell_sp.athinput', 'pol', pol, {}),
           ('shell_sp.athinput', 'pol4', dict(pol, **{
               'output9/file_type': 'rst', 'output9/dcycle': 2}), {'ranks': 4}),
           ('rad_nogas.athinput', 'nogas', {}, {}),
           ('rad_nogas.athinput', 'nogas_mean', mean, {})]
    # (the long runs first, the 6-cycle contacts last; --jobs of them at once)
    sp.sort(key=lambda q: (q[1][:2] == 'ct', q[1][:3] not in ('pol', 'tur')))
    d = dict(zip([q[1] for q in sp], c.runs(sp, c.jobs)))
    out = {}
    for r in HYD_RS:
        out['v_in_' + r] = box_wave(d['box_' + r], 'hydro_w')['v_in']
        if r in rat:
            vm = box_wave(d['box_mean_' + r], 'hydro_w')['v_in']
            out['v_ratio_' + r] = out['v_in_' + r]/vm
        for t in ('', '_shear'):
            e = [vett.read_blocks(q) for q in vett.bins(d['ct%s_%s' % (t, r)], 'vet')]
            out['dE%s_%s' % (t, r)] = max(float(np.abs(b[1]['vet_e']/a[1]['vet_e'] -
                                                       1.0).max()) for a, b in
                                          zip(e[0], e[-1]))
    v3 = box_wave(d['int_rk3'], 'hydro_w')['v_in']
    v3h = box_wave(d['int_rk3'], 'hydro_w', 1)['v_in']
    for i in integ:
        v = box_wave(d['int_' + i], 'hydro_w', 1 if i == 'imex3' else -1)['v_in']
        out['dv_' + i] = abs(v/(v3h if i == 'imex3' else v3) - 1.0)
    out['dv_mean'] = abs(box_wave(d['int_mean_rk3'], 'hydro_w')['v_in']/v3 - 1.0)
    for r in ('hllc', 'hlle'):
        L = [pulse_L1(d['pulse_%s_%d' % (r, n)], d['pulse_rest_%s_%d' % (r, n)])[-1]
             for n in (256, 512)]
        out['L1_' + r] = L
        out['order_' + r] = float(np.log2(L[0]/L[1]))
        # (against the independent solver's pulse: moving, at rest)
        Le = [pulse_exact(d['pulse_%s_%d' % (r, n)], d['pulse_rest_%s_%d' % (r, n)])
              for n in (256, 512)]
        out['L1_exact_' + r], out['L1_exact512_' + r] = Le
        out['order_exact_' + r] = [float(np.log2(q/w)) for q, w in zip(*Le)]
    for q in ('ppm', 'hlle'):
        out['seam_' + q], out['inside_' + q] = cs_turned(d['turn_' + q])
    p, g = [d['pol'], d['pol4']], [d['nogas'], d['nogas_mean']]
    # (the drifts of these 4 cycles times 8/4: the bounds are for 8)
    out.update({k + '_pol': 2.0*v for k, v in am_budget(p[0], 'sp').items()
                if k != 'dLz_gr'})
    out['maxdiff_ranks'] = vett.compare_dirs(p[0], p[1])[1]
    rst = vett.glob_rst(p[1])
    z = c.run('', 'pol_rst', {'time/nlim': 4, 'output9/dcycle': 1000000}, ranks=4,
              restart=os.path.abspath(rst[1]))   # (0: the start)
    out['maxdiff_restart'] = vett.compare_dirs(p[1], z, last_only=True)[1]
    c.join()   # (the restart has read its file)
    for f in rst:
        os.remove(f)
    out['maxdiff_nogas'] = vett.compare_dirs(*g)[1]
    out['nogas_fatal'] = 0
    try:
        c.run('rad_nogas.athinput', 'nogas_hydro', key, wait=True)
    except RuntimeError:
        lg = open(os.path.join(c.dir, 'nogas_hydro', 'run.log')).read()
        out['nogas_fatal'] = int('FATAL' in lg and 'needs <hydro> or <mhd>' in lg)
    out['warnings'] = warn(*d.values(), z)
    return out


def t_x1_force(c):
    """a static scattering column, rho ~ exp(-x1/H), dr = H, steady flux F, one cycle: an
    opaque cell takes the momentum rho kappa F/c dt, so v = kappa F/c dt.
    err: max |v c/(kappa F dt) - 1| over the opaque cells (the x1 face opacity by depth;
    the harmonic mean gave 4 R/(1 + R)^2 = 1/cosh(1/2)^2 = 0.786 of the force, err
    0.214)."""
    d = c.run('nlte_eps1e-1.athinput', 'run', {
        'mesh/nx1': 20, 'meshblock/nx1': 20, 'time/nlim': 1, 'rad_vet/kappa_p': 0,
        'rad_vet/kappa_s': 1, 'rad_vet/gas_feedback': 'true', 'rad_vet/implicit_cfl': 1,
        'rad_vet/implicit_bc_x1min': 'flux', 'rad_vet/implicit_flux_x1min': 1e-8,
        'rad_vet/steady_init': 'steady', 'rad_vet/steady_n': 100,
        'problem/user_srcs': 'false', 'output1/variable': 'hydro_w'})
    h = vett.last_bin(d, 'hydro_w')
    return dict(err=float(np.abs(h['velx'][..., 1:12]/(1e-8*h['time']) - 1.0).max()),
                warnings=warn(d))


def t_lat_force(c):
    """static opaque scattering gas on a spherical-polar wedge, E ~ 1 + 0.3 cos(x2 or x3),
    every other cell along it 3 or 10 times as dense, one cycle, the lateral pressure by
    depth: each cell takes the momentum rho kappa F/c dt of its energy flux F.
    err: max |v c/(kappa F dt) - 1| where F > 0.3 max F.
    (mean: (1 + R)/(2 R) of the force in the dense cells, (1 + R)/2 in the others.)"""
    err, w = 0.0, 0
    for n in (2, 3):
        for R in (3, 10):
            d = c.run('shell_sp.athinput', 'x%d_%d' % (n, R), {
                'mesh/x1min': 3, 'mesh/nx1': 8, 'meshblock/nx1': 8, 'mesh/nx2': 16,
                'meshblock/nx2': 16, 'mesh/nx3': 16, 'meshblock/nx3': 16, 'time/nlim': 1,
                'time/evolution': 'kinematic', 'hydro/rsolver': 'advect',
                'problem/gas_rot': 0, 'problem/gas_rho': 1e4, 'problem/gas_temp': 1e-12,
                'problem/e_amp': 0, 'problem/e_out': 1e-8, 'problem/lat_amp': 0.3,
                'problem/lat_l2': 3 - n, 'problem/lat_l3': n - 2,
                'problem/rho_step_lat': R, 'problem/rho_step_dir': n,
                'problem/user_hist': 'false', 'problem/am_hist': 'false',
                'rad_vet/kappa_s': 1, 'rad_vet/implicit_ebath_x1max': 1e-8,
                'output2/variable': 'hydro_w'})
            h, F = vett.last_bin(d, 'hydro_w'), vett.last_bin(d, 'vet')['vet_phi%d' % n]
            v = h['vely' if n == 2 else 'velz']*10.0/h['time']   # (c = 10)
            s = np.abs(F) > 0.3*np.abs(F).max()
            err = max(err, float(np.abs(v[s]/F[s] - 1.0).max()))
            w += warn(d)
    return dict(err=err, warnings=w)


def t_lat_dark(c):
    """gas at T = 1 on a spherical-polar wedge, every 16th of 32 cells along theta or phi
    R times as dense (R = 30, 100, 300, 2000: about 0.3, 1, 3, 20 deep), the gas between
    thin (about 0.01 a cell) and darker: the sheets' light crosses into it.  err_R: max
    over theta, phi of |F/F_exact - 1|, F the flux out of a sheet on both sides (the cells
    beside it), F_exact by long characteristics through the same cells
    (ref/lat_dark_exact.json, about 1 %).  Too low, a known limit: H is small on both
    sides of a glowing cell, and so is the share of the rays' own face sum."""
    out = dict(warnings=0)
    ref = json.load(open(os.path.join(HERE, 'ref', 'lat_dark_exact.json')))
    arms, sp = [(R, n) for R in (30, 100, 300, 2000) for n in (2, 3)], []
    for R, n in arms:
        nx = {2: 8, 3: 8, n: 32}
        sp.append(('shell_sp.athinput', 'x%d_%d' % (n, R), {
            'mesh/x1min': 3, 'mesh/ox1_bc': 'outflow', 'mesh/nx1': 8,
            'meshblock/nx1': 8, 'mesh/nx2': nx[2], 'meshblock/nx2': nx[2],
            'mesh/nx3': nx[3], 'meshblock/nx3': nx[3], 'time/nlim': 6,
            'time/evolution': 'kinematic', 'hydro/rsolver': 'advect',
            'problem/gas_rot': 0, 'problem/gas_rho': 1e4, 'problem/gas_temp': 1,
            'problem/e_amp': 0, 'problem/e_out': 1e-3, 'problem/lat_amp': 0,
            'problem/rho_step_lat': R, 'problem/rho_step_dir': n,
            'problem/rho_step_n': 16, 'problem/user_hist': 'false',
            'problem/am_hist': 'false', 'rad_vet/kappa_s': 0,
            'rad_vet/kappa_p': 5e-6, 'rad_vet/implicit_bc_x1max': 'marshak',
            'rad_vet/implicit_ebath_x1max': 1e-12}, {}))
    err = dict.fromkeys(('err_30', 'err_100', 'err_300', 'err_2000'), 0.0)
    for (R, n), d in zip(arms, c.runs(sp, c.jobs)):
        f = np.moveaxis(vett.last_bin(d, 'vet')['vet_phi%d' % n], 3 - n, 0)
        out['warnings'] += warn(d)
        F = f[16].sum() - f[14].sum()
        err['err_%d' % R] = max(err['err_%d' % R],
                                abs(float(F/ref['%d_%d' % (R, n)]) - 1.0))
    out.update(err)
    return out


C_CS = 10.0   # the light speed of shell_cs.athinput
# the cubed-sphere panels' axes (cubed_sphere::PanelFrame): a, b, n
CS_PANELS = np.array([[[0, 1, 0], [0, 0, 1], [1, 0, 0]], [[-1, 0, 0], [0, 0, 1], [0, 1,
                                                                                  0]],
                      [[0, -1, 0], [0, 0, 1], [-1, 0, 0]], [[0, 1, 0], [-1, 0, 0], [0, 0,
                                                                                    1]],
                      [[1, 0, 0], [0, 0, 1], [0, -1, 0]], [[0, 1, 0], [1, 0, 0], [0, 0,
                                                                                  -1]]],
                     float)


def t_lat_force_cs(c):
    """lat_force on the cubed sphere, E ~ 1 + 0.3 mu about a vertex, every other of 16 rows
    along xi or eta of each panel 1, 3 or 10 times as dense, a row W = 3 cells wide, the
    lateral pressure by depth: max |n.F/n.Phi - 1| of the flux F (force) of W x W cells
    against their mean energy flux Phi, n the stepped faces' normal, where the exact flux of
    the diffusing light, |n.grad mu| / r, is above 0.3 of its max.
    in: dense rows inside the panels, seam: at a panel's edge and corners.  (Rows of one cell:
    where two panels' rows meet out of step the corner is not resolved, and Phi, the
    yardstick, is itself off there by as much as F.)"""
    n, W, out, w = 16, 3, {}, 0
    y = np.tan(0.25*np.pi*(2.0*(np.arange(n*W) + 0.5)/(n*W) - 1.0))
    om = (1 + y*y)[:, None]*(1 + y*y)/(1 + y[:, None]**2 + y*y)**1.5   # (a cell's solid angle)
    def rows(z):
        """the mean over W x W cells of (panel, k, j, i)"""
        q = om[None, :, :, None]
        a, b = [v.reshape(len(v), n, W, n, W, -1).sum((2, 4)) for v in (z*q, 0*z + q)]
        return a/b
    x = 0.25*np.pi*(2.0*(np.arange(n) + 0.5)/n - 1.0)
    et, xi = np.meshgrid(x, x, indexing='ij')
    k, j = np.meshgrid(range(n), range(n), indexing='ij')
    sm = ((k % (n - 1) == 0) | (j % (n - 1) == 0))[None, :, :, None]
    a, b, m = [CS_PANELS[:, q, :, None, None]
               for q in range(3)]   # (panel, component, k, j)
    fx, fe = [np.arctan(v) for v in np.meshgrid(y, y)]   # (the cells')
    r = a*np.tan(fx) + b*np.tan(fe) + m
    r = r/np.sqrt((r*r).sum(1, keepdims=True))
    ph = np.stack([-r[:, 1], r[:, 0], 0*r[:, 0]], 1)/np.hypot(r[:, 0], r[:, 1])[:, None]
    fr = (r, np.cross(ph, r, axis=1), ph)   # the dumps' frame: r, theta, phi
    for R, q in ((1, 2), (3, 2), (3, 3), (10, 2), (10, 3)):
        nf, nc = [(a*np.cos(u) - m*np.sin(u)) if q == 2 else (b*np.cos(v) - m*np.sin(v))
                  for u, v in ((fx, fe), (xi, et))]
        d = c.run('shell_cs.athinput', 'x%d_%d' % (q, R), {
            'mesh/nx1': 8, 'meshblock/nx1': 8, 'mesh/nx2': n*W, 'mesh/nx3': n*W,
            'meshblock/nx2': n*W, 'meshblock/nx3': n*W, 'time/nlim': 1,
            'time/evolution': 'kinematic', 'hydro/rsolver': 'advect',
            'problem/gas_rot': 0, 'problem/gas_vr': 0, 'problem/rho_lat_amp': 0,
            'problem/gas_rho': 1e4,
            'problem/gas_temp': 1e-12, 'problem/e_amp': 0, 'problem/e_out': 1e-8,
            'problem/lat_amp': 0.3, 'problem/rho_step_lat': R,
            'problem/rho_step_dir': q if R != 1 else None,   # (read only with a step)
            'problem/rho_step_w': W,
            'problem/user_hist': 'false', 'problem/am_hist': 'false',
            'rad_vet/kappa_s': 1, 'rad_vet/kappa_p': 0})
        bl = [[y for _, y in vett.read_blocks(vett.bins(d, v)[-1])] for v in
              ('vet', 'hydro_u')]
        f, g = [rows(sum(np.array([z[v + str(i + 1)] for z in bl[0]])*(e*nf).sum(1)[..., None]
                         for i, e in enumerate(fr))) for v in ('vet_f', 'vet_phi')]
        rho = rows(np.array([z['dens'] for z in bl[1]]))
        r1 = np.array([np.linspace(z[0], z[1], g.shape[-1] + 1) for z, _ in
                       vett.read_blocks(vett.bins(d, 'vet')[-1])])
        gx = np.abs(nc.sum(1)/3**0.5)[..., None]*2.0/(r1[:, 1:] + r1[:, :-1])[:, None, None]
        s = (gx > 0.3*gx.max()) & (rho > 0.5*rho.max())
        e = np.abs(f/np.where(s, g, 1.0) - 1.0)
        for t, z in (('in', s & ~sm), ('seam', s & sm)):
            u = '%s_%d' % (t, R)
            out[u] = max(out.get(u, 0.0), float(e[z].max()))
        w += warn(d)
    return dict(out, warnings=w)


def t_ray_mirror(c):
    """the shell at rest, its start symmetric about the middles of theta and phi, one
    cycle, uniform and with every other row along theta 10 times as dense: mirror images
    alike. 15 x 15 lateral cells (theta mirror only): rays tangent at a cell centre; 15 x
    16 (both): a turned ray's foot on its own row, next to a denser one.
    d, p: largest mirror difference of the rays' tensor and of the gas momentum (of its
    max). (The phi mirror of an odd phi count: 1e-5, two wall directions equally near,
    ScTop3.)"""
    out = dict(d=0.0, p=0.0, warnings=0)
    for n3, s in ((15, 1), (15, 10), (16, 1), (16, 10)):
        d = c.run('shell_sp.athinput', 'n%d_%d' % (n3, s), dict(TIGHT, **{
            'mesh/nx2': 15, 'meshblock/nx2': 15, 'mesh/nx3': n3, 'meshblock/nx3': n3,
            'mesh/layout_invariant_mode': 'block', 'time/nlim': 1, 'problem/gas_rot': 0,
            'problem/lat_l2': 2, 'problem/lat_l3': 1, 'rad_vet/kappa_s': 0.1},
            **({'problem/rho_step_lat': s, 'problem/rho_step_dir': 2} if s > 1 else {})))
        out['warnings'] += warn(d)
        for k, v, f, q in (('d', 'vet_vet', 'vet_d', ('11', '22', '33', '12', '13',
                                                      '23')),
                           ('p', 'hydro_u', 'mom', '123')):
            h = vett.last_bin(d, v)
            m = 1.0 if k == 'd' else max(np.abs(h[f + x]).max() for x in q)
            for x in q:
                a = h[f + x]
                e = [np.abs(a - (-1)**x.count('2')*a[:, ::-1]).max()]
                if n3 == 16:
                    e.append(np.abs(a - (-1)**x.count('3')*a[::-1]).max())
                out[k] = max(out[k], float(max(e)/m))
    return out


def t_restart_sp(c):
    return restart_pair(c, 'shell_sp.athinput', 16, 8, apart=True, longer=SHELL_RUN['sp'])


def t_restart_cs(c):
    return restart_pair(c, 'shell_cs.athinput', 8, 4, apart=True, longer=SHELL_RUN['cs'])


def t_restart_first(c):
    """every deck with radiation: 3 cycles straight against a restart from the file of cycle 0,
    bitwise (gas, light, histories).  What the first solve makes for itself (the face fluxes
    of a start that is given) is not in that file yet: the restart must make it too.  The
    shells begin without a flux, so the columns of the wedge and of the cube run without
    their steady start too (_given).  Not star_small, whose tables a --star-exe reads."""
    out = {}
    names = [f[:-len('.athinput')] for f in sorted(os.listdir(DECKS)) if f.endswith('.athinput')]
    for q in names + ['rhse_sp_given', 'rhse_cs_given']:
        f = q.replace('_given', '') + '.athinput'
        dk = vett.parse_deck_text(open(os.path.join(DECKS, f)).read())
        if 'rad_vet' not in dk or q == 'star_small':
            continue
        o = {'time/tlim': 1.0e30}   # (3 cycles, whatever the deck's end)
        if q.endswith('_given'):
            o['rad_vet/steady_init'] = 'given'
        for b, k in dk.items():
            if b.startswith('output') and k.get('file_type') == 'hst':
                o[b + '/dcycle'] = 1
        gas = [g + '_w' for g in ('mhd', 'hydro') if g in dk]   # (none: light alone)
        for b, v in zip(('output7', 'output8'), ['vet'] + gas[:1]):
            o.update({b + '/file_type': 'bin', b + '/bin_double': 'true', b + '/variable': v,
                      b + '/dt': 1.0e30, b + '/id': 'first_' + v})
        if 'vet_shock_ref' in dk['problem']:
            o['problem/vet_shock_ref'] = os.path.join(
                HERE, 'ref', os.path.basename(dk['problem']['vet_shock_ref']))
        if q == 'geo_objects':   # (its tests name the objects)
            o.update({'problem/cyl0_' + k: v for k, v in dict(x=0.4, y=0.0, z=0.0, r=0.1,
                                                              rho=1.0, t=1.0).items()})
        out[q] = restart_pair(c, f, 3, 1000000, o, sub=q + '/', first=True)['maxdiff']
    return out


def lc_redo(c, o, fr):
    """dt_retry, long characteristics: cycle 4 fails at its end and is redone at the same dt, by the
    retry and by a failed step's redo.  redo_restored: of the arrays the redo starts from
    (gas, E, F, their old vectors, the closure sets, I^n) those whose bits are not the
    first attempt's (dbg_rst_sums; the light of two steps before is the one that is gone);
    redo_twin: the two redone runs, all dumps; redo_dt_err: the redone step against the
    undisturbed one, over that step's own error in time (the step against two halves), the
    largest of E and the gas's energy, each the largest cell's; redo_diff, dt_err: E's
    two numbers over the largest E."""
    q = dict(o, **{'time/nlim': 6, 'output1/dcycle': 1, 'output2/dcycle': 1,
                   'rad_vet/dbg_rst_sums': 4})
    f = dict(q, **{'time/dt_retry_force_cycle': 4, 'time/dt_retry_force_fac': 1.0})
    deck = 'shell_sp.athinput'
    s = c.run(deck, 'end_straight', q)
    a = c.run(deck, 'end_retry', f)
    b = c.run(deck, 'end_redo', dict(f, **fr, **{'time/dt_retry_force_fac': 1.0}))
    h = c.run(deck, 'end_half', dict(f, **{'time/dt_retry_force_fac': 0.5,
                                           'time/dt_retry_regrow': 1.0}))
    left = 0
    for d in (a, b):
        x = re.findall(r'^FRDBG cycle 4 s1 (\S+) ([0-9a-f]{16}) n (\S+)',
                       open(os.path.join(d, 'run.log')).read(), re.M)
        n = len(x)//2
        keep = ('rad_u0', 'hyd_u0', 'hyd_w0', 't2k1', 't2pf1', 'cln_mn', 'cln_mc', 'opac',
                'vet_prev', 'I_n')
        one, two = dict((v[0], v[1:]) for v in x[:n]), dict((v[0], v[1:]) for v in x[n:])
        left += (one.keys() != two.keys()) + sum(one[k] != two[k] for k in keep)
        left += float(one['I_n'][1]) <= 0
    rat, e = 0.0, []
    for var, name in (('vet', 'vet_e'), ('hydro_u', 'ener')):
        x = {d: vett.read_bin([p for p in vett.bins(d, var)
                               if vett.read_bin(p)['cycle'] == n][0])
             for d, n in ((s, 5), (a, 5), (h, 6))}
        if abs(x[s]['time'] - x[h]['time']) > 1e-12*x[s]['time']:
            raise RuntimeError('the two halves do not end with the step')
        d, t = (np.abs(x[p][name] - x[s][name]).max() for p in (a, h))
        rat = max(rat, d/t)
        e.append((d/np.abs(x[s][name]).max(), t/np.abs(x[s][name]).max()))
    return dict(redo_restored=left, redo_twin=vett.compare_dirs(a, b)[1], redo_dt_err=rat,
                redo_diff=e[0][0], dt_err=e[0][1])


def t_dt_retry(c):
    """a forced dt_retry with factor 1 repeats the step exactly; factor 0.5 runs on.  The
    forced retry redone as a failed step (dt_retry_force_redo): the redo keeps the
    tolerance of any step, so factor 1 is again the straight run (redo_maxdiff); factor
    0.5 converges (CLEAN RETRY lines, no CLEAN WARNING), 1 vs 1 x 2 MeshBlocks in tile
    mode and a restart just after the redo bitwise.
    cut_*: in the first step, which is redone (ClosureRedo), a hot bath above a closed
    bottom draws the ray cut from shell 19 to 9 and the stored rays are re-made below their
    base (pad 8: from shell 10 to 0): as with every shell stored from the start (pad 32),
    and after a restart.  (The redo put I^0 back without its layout: every old ray was read
    shells off, the top ones past the array's end.)
    ray_lc with a stored light: a step that fails after its build has written over the
    light of two steps before, so its redo takes the other second-order formula.  There
    maxdiff and redo_maxdiff take a failure of stage 1, before the build (bits again), and
    LcRedo adds the failure at the step's end."""
    o = {'time/nlim': 16, 'time/dt_retry': 'true'}
    lc = (str(c.keys.get('rad_vet/ray_lc_old', '3')) != '0' and   # (the light is stored)
          c.keys.get('rad_vet/closure', 'vet') == 'vet')
    st1 = {'time/dt_retry_force_stage': 1} if lc else {}
    fr = {'time/dt_retry_force_cycle': 4, 'time/dt_retry_force_redo': 'true'}
    fh = dict(fr, **{'time/dt_retry_force_fac': 0.5})
    sp = 'shell_sp.athinput'

    def factors(c):
        a, b, g, r = c.runs([(sp, tag, dict(o, **k), {}) for tag, k in (
            ('straight', {}),
            ('retry1', dict(st1, **{'time/dt_retry_force_cycle': 4,
                                    'time/dt_retry_force_fac': 1.0})),
            ('retry05', {'time/dt_retry_force_cycle': 4, 'time/dt_retry_force_fac': 0.5}),
            ('redo1', dict(fr, **st1, **{'time/dt_retry_force_fac': 1.0})))], c.jobs)
        nf, mx, _ = vett.compare_dirs(a, b)
        nret = [open(os.path.join(x, 'run.log')).read().count('DT_RETRY cycle=')
                for x in (b, g)]
        return dict(files=nf, maxdiff=mx, retries_fac1=nret[0], retries_fac05=nret[1],
                    redo_maxdiff=vett.compare_dirs(a, r)[1])

    def redo(c):
        return lc_redo(c, o, fr) if lc else dict.fromkeys(
            ('redo_restored', 'redo_twin', 'redo_dt_err'), SKIPPED)

    def redo05(c):
        lo = dict(o, **dict(fh, **{'time/nlim': 8, 'mesh/nghost': 3, 'mesh/nx2': 16,
                                   'mesh/nx3': 16, 'meshblock/nx2': 16,
                                   'meshblock/nx3': 16}))
        r, b = c.runs([(sp, 'redo05', lo, {}),
                       (sp, 'redo05_mb1x2', dict(lo, **{'meshblock/nx3': 8}), {})], c.jobs)
        t = open(os.path.join(r, 'run.log')).read()
        return dict(redo05_retry_lines=t.count('CLEAN RETRY'),
                    redo05_warnings=vett.warnings(t),
                    redo05_layout_maxdiff=vett.compare_dirs(r, b)[1])

    def redo_rst(c):
        return dict(redo05_restart_maxdiff=restart_pair(
            c, sp, 16, 5, dict(o, **fh), sub='redo_rst/')['maxdiff'])

    def cut(c):
        k = dict(FOOT, **{'mesh/use_polar_boundary': 'false', 'mesh/nx1': 32,
                          'mesh/f_stretch_r': -np.log(5/3), 'meshblock/nx1': 32,
                          'rad_vet/kappa_s': 0.2, 'rad_vet/ray_cut_r': 0.003,
                          'rad_vet/implicit_ebath_x1max': 1.0e6,
                          'rad_vet/implicit_cfl': 30, 'rad_vet/ray_cut_pad': 8,
                          'problem/e_out': 1.0, 'rad_vet/verbose': 1, 'time/nlim': 4},
                 **SHUT)
        dk = 'bath_uniform.athinput'
        out, b = c.par(lambda c: restart_pair(c, dk, 4, 2, k, sub='cut/'),
                       lambda c: c.run(dk, 'cut/pad32', dict(k, **{
                           'rad_vet/ray_cut_pad': 32})))
        a = os.path.join(c.dir, 'cut', 'straight')
        t = open(os.path.join(a, 'run.log')).read()
        return dict(cut_restart_maxdiff=out['maxdiff'],
                    cut_remakes=t.count('CLEAN ray TD re-make cycle 0 ')
                    if c.keys.get('rad_vet/closure', 'vet') == 'vet' else SKIPPED,
                    cut_pad_maxdiff=vett.compare_dirs(a, b)[1])
    out = {}
    for q in c.par(factors, redo, redo05, redo_rst, cut):
        out.update(q)
    return out


def t_dt_retry_rst(c):
    """a cycle that fails twice in a row (dt/4, then back up, x 1.5 a cycle), lines with a
    stored light, 2 MeshBlocks of the wedge and the 6 of the cubed sphere: 10 cycles
    straight against 5 + a restart to 10, the file written while the cap still lasts, on 1
    and on 2 ranks (maxdiff_*), and 1 against 2 ranks (ranks_*).  retries: of all runs, 2 a
    straight one; inside: runs whose file was written under the cap; relaid: times the
    held stretches of the old light were laid anew from the failure on (they stay those of
    the step that failed); warnings: CLEAN WARNINGs"""
    out = dict(retries=0, inside=0, relaid=0, warnings=0)
    top = c.dir
    for g, k in (('sp', {'mesh/nx3': 16, 'meshblock/nx3': 8}), ('cs', {})):
        o = dict(k, **{'time/dt_retry': 'true', 'time/dt_retry_force_cycle': 4,
                       'time/dt_retry_force_n': 2, 'time/dt_retry_regrow': 1.5,
                       'rad_vet/verbose': 1})
        d = {}
        for n in (1, 2):
            c.dir = os.path.join(top, '%s_np%d' % (g, n))
            out['maxdiff_%s_np%d' % (g, n)] = restart_pair(
                c, 'shell_%s.athinput' % g, 10, 5, o, ranks=n)['maxdiff']
            d[n] = os.path.join(c.dir, 'straight')
            t = open(os.path.join(d[n], 'run.log')).read()
            r = open(os.path.join(c.dir, 'restarted', 'run.log')).read()
            out['retries'] += t.count('DT_RETRY cycle=')
            out['inside'] += ('DT_RETRY recovered' in r and
                              'DT_RETRY cycle=' not in r)
            out['relaid'] += (t[t.find('DT_RETRY cycle='):] + r).count(
                "the light's lag held at")
            out['warnings'] += vett.warnings(t) + vett.warnings(r)
        out['ranks_' + g] = vett.compare_dirs(d[1], d[2])[1]
    c.dir = top
    return out


# ---------------------------------------------------------------------------------------
# layout invariance (tile mode): 1 MeshBlock vs 2 x 2 MeshBlocks, bitwise

TIGHT = geotests.TIGHT
FEW, FEW_ALL = geotests.FEW, geotests.FEW_ALL

# star settings the layout test cannot take: the 2 x 2 difference (bound 1e-8) is 7e-8 on
# the 60 deg wedge and 8e-8 with the budget norms; dfloor_keep_velocity
# creates energy where the density floor acts (no floor_pay with this ideal gas)
LAYOUT_OFF = {'mesh/x3max': 1.5707963267948966,
              'hydro/dfloor_keep_velocity': 'false'}


def t_layout_tile(c):
    """tile mode with 8 x 8 tiles: one MeshBlock vs 1 x 2 MeshBlocks (along phi, mirror
    theta walls of the ray sweep) and vs 2 x 2 MeshBlocks (vacuum theta walls: the mirror
    walls need one MeshBlock along theta).  dfl: 1 vs 1 x 2 again with
    hydro/dfloor_flux_limit and dfloor just below the gas density (the outflow limiter
    acts in every cell; sdirk2's stage-2 donor across a MeshBlock face is a ghost), and
    that run's energy and L_z drifts (am_budget).  fofc: 1 vs 1 x 2 with hydro/fofc and
    that dfloor (fo_fofc first-order cell-stages > 0), with its energy and L_z drifts
    (dM_fofc is the density floor's own mass, reported)."""
    o = {'time/nlim': 8, 'mesh/nghost': 3, 'mesh/nx2': 16, 'mesh/nx3': 16,
         'mesh/layout_invariant_mode': 'tile', 'mesh/layout_tile': 8,
         'meshblock/nx2': 16, 'meshblock/nx3': 16}
    o.update(LAYOUT_OFF)
    # (GL 8 x 16, 128 directions, not LAYOUT_OFF's 16 x 32, for time; the same
    # paths: tile mode, mirror and vacuum theta walls, 16 theta rows, as hst_ranks)
    out = {}
    for tag, wall, mb2 in (('1x2', 'mirror', 16), ('2x2', 'vacuum', 8)):
        a = c.run('shell_sp.athinput', 'mb1_' + wall, dict(o))
        b = c.run('shell_sp.athinput', 'mb' + tag, dict(o, **{'meshblock/nx2': mb2,
                                                              'meshblock/nx3': 8}))
        nf, mx, mr = vett.compare_dirs(a, b)
        out['maxdiff_' + tag], out['maxrel_' + tag] = mx, mr
    o.update({'hydro/dfloor_flux_limit': 'true',
              'hydro/dfloor': 99.9})
    a = c.run('shell_sp.athinput', 'mb1_dfl', dict(o))
    b = c.run('shell_sp.athinput', 'mb1x2_dfl', dict(o, **{'meshblock/nx3': 8}))
    out['maxdiff_dfl'] = vett.compare_dirs(a, b)[1]
    out.update({k + '_dfl': v for k, v in am_budget(b, 'sp').items() if k != 'dLz_gr'})
    # (fofc: the same with hydro/fofc and that dfloor without the outflow limiter, so the
    # trial state floors and FOFC replaces fluxes; its trial reads the u0 ghosts too; an
    # event log every 2 cycles, whose rows reset its interval counter: fo_fofc is the
    # run's total all the same)
    o.update({'hydro/dfloor_flux_limit': 'false', 'hydro/fofc': 'true',
              'output9/file_type': 'log', 'output9/dcycle': 2})
    a = c.run('shell_sp.athinput', 'mb1_fofc', dict(o))
    b = c.run('shell_sp.athinput', 'mb1x2_fofc', dict(o, **{'meshblock/nx3': 8}))
    out['maxdiff_fofc'] = vett.compare_dirs(a, b)[1]
    out.update({k + '_fofc': v for k, v in am_budget(b, 'sp').items() if k != 'dLz_gr'})
    out['fo_fofc'] = fofc_cells(b)
    return out


def t_hst_ranks(c):
    """the history files (hydro.hst and the problem's user.hst, %24.16e) and dumps of one
    deck on 1, 2, 4 and 8 ranks with different MeshBlock splits of whole tiles: the
    histories byte for byte (diff_*: the number of files that differ), the dumps' values
    (maxdiff_*).  sp: the rotating shell of layout_tile, 8 x 8 tiles, MeshBlocks 16 x 64
    (1 rank), 16 x 32 (2), 16 x 8 (2 ranks x 4), 16 x 16 (4), 16 x 8 (8) along phi; cs:
    the am_wb FOFC shell (fofc_cs), 8 x 8 tiles, one MeshBlock per panel (1 rank) vs 2 x 2
    per panel (2, 4, 8 ranks); df: the sp shell with no layout_tile named (the fresh
    default 16, df_tile16: runs that logged it), 16 x 64 (1 rank) vs 16 x 16 (4).  The
    runs one at a time: an sp run's first step redoes its closure 6 times, each with a
    table build; all 17 ranks at once crawled past the time limit beside other tests.
    GL 8 x 16 (128 directions; the deck's 16 x 32): the mirror walls' tables
    (vet_gd_wall_flux) cost ~n^2 per wall point and every rank builds its own blocks', 2250
    CPU-s a run at 512, 22 at 128.  The paths are the same: mirror theta walls, a band of 53
    cells over 16 theta rows."""
    o = dict(LAYOUT_OFF, **{'time/nlim': 6, 'mesh/nghost': 3, 'mesh/nx2': 16,
                            'mesh/nx3': 64, 'mesh/layout_tile': 8, 'meshblock/nx2': 16})
    out, groups = {'warnings': 0}, []
    for tag, deck, o, runs in (
            ('sp', 'shell_sp.athinput', o,
             ((1, 64), (2, 32), (2, 8), (4, 16), (8, 8))),
            ('cs', 'fofc_cs.athinput', {'time/nlim': 6, 'mesh/layout_tile': 8},
             ((1, 16), (2, 8), (4, 8), (8, 8))),
            ('df', 'shell_sp.athinput', dict(o, **{'mesh/layout_tile': None}),
             ((1, 64), (4, 16)))):
        ds = c.runs([(deck, '%s_r%d_mb%d' % (tag, r, n), dict(o, **{
            'meshblock/nx3': n, 'meshblock/nx2': o.get('meshblock/nx2', n)}),
            dict(ranks=r, timeout=2700)) for r, n in runs], at_once=1)
        groups.append((tag, ds))
    for tag, ds in groups:
        fs = [os.path.basename(f) for f in vett.hsts(ds[0])]
        out['files_' + tag] = len(fs)
        out['diff_' + tag] = sum(not os.path.exists(os.path.join(d, f)) or
                                 open(os.path.join(ds[0], f), 'rb').read() !=
                                 open(os.path.join(d, f), 'rb').read()
                                 for d in ds[1:] for f in fs)
        out['maxdiff_' + tag] = max(vett.compare_dirs(ds[0], d)[1] for d in ds[1:])
        out['warnings'] += warn(*ds)
    out['df_tile16'] = sum('layout_tile = 16 (fresh default)' in open(os.path.join(
        c.dir, 'df_r%d_mb%d' % rn, 'run.log')).read() for rn in ((1, 64), (4, 16)))
    return out


def t_layout_cs(c):
    """tile mode (8 x 8 tiles) on the cubed sphere, an optically thin rotating shell:
    one MeshBlock per panel vs 2 x 2, 8 cycles:
    identical; dark: the same with closure_ray_min = 1 (most cells hold no rays).  The
    rays' flux through a lateral MeshBlock face is one value, the upper cell's.  dE, dLz
    of the 2 x 2 run."""
    o = {'time/nlim': 8, 'mesh/nghost': 3, 'mesh/nx2': 16, 'mesh/nx3': 16,
         'meshblock/nx2': 16, 'meshblock/nx3': 16, 'rad_vet/kappa_p': 0.1,
         'rad_vet/kappa_e': 0.1, 'rad_vet/kappa_s': 0.5}
    out = {'warnings': 0}
    for tag, q in (('', {}), ('_dark', {'rad_vet/closure_ray_min': 1.0})):
        a = c.run('shell_cs.athinput', 'mb1' + tag, dict(o, **q))
        b = c.run('shell_cs.athinput', 'mb22' + tag, dict(o, **dict(q, **{
            'meshblock/nx2': 8, 'meshblock/nx3': 8})))
        out['maxdiff' + tag] = max(vett._bin_diff(x, y)[0]
                                   for x, y in vett.pairs(vett.bins(a), vett.bins(b)))
        out.update({k + tag: v for k, v in am_budget(b, 'cs').items() if k != 'dLz_gr'})
        out['warnings'] += warn(b)
    return out


def t_fofc_layout_cs(c):
    """FOFC on the cubed sphere (a hydro shell): one MeshBlock per panel vs 2 x 2 (_mb22),
    2 along r (_r2) and 2 x 2 x 2 (_r2mb22): identical, with the flags of the same-panel
    ghosts taken from their owner (hydro/fofc_flag_exchange); restart (4 + 4 cycles) and a
    forced dt_retry with factor 1 of the 2 x 2 run: identical; its E and L_z drifts (the
    density floor acts: its mass).  dM: the drift of a fast shell where only the energy
    floor acts."""
    mb = {'meshblock/nx2': 8, 'meshblock/nx3': 8}
    r2 = {'meshblock/nx1': 12}
    deck = 'fofc_cs.athinput'

    def diff(x, y):
        return max(vett._bin_diff(p, q)[0]
                   for p, q in vett.pairs(vett.bins(x), vett.bins(y)))
    a = c.run(deck, 'mb1', {})
    b = c.run(deck, 'mb22', dict(mb, **{'output9/file_type': 'log', 'output9/dcycle': 2}))
    out = dict(maxdiff_mb22=diff(a, b), maxdiff_r2=diff(a, c.run(deck, 'r2', dict(r2))),
               maxdiff_r2mb22=diff(a, c.run(deck, 'r2mb22', dict(mb, **r2))))
    out['fo_fofc'] = fofc_cells(b)
    out['maxdiff_restart'] = restart_pair(c, deck, 8, 4, mb)['maxdiff']
    o = dict(mb, **{'time/dt_retry': 'true'})
    g = c.run(deck, 'retry1', dict(o, **{'time/dt_retry_force_cycle': 4,
                                         'time/dt_retry_force_fac': 1.0}))
    out['maxdiff_retry'] = diff(c.run(deck, 'retry0', o), g)
    m = c.run(deck, 'mass', dict(mb, **{'hydro/dfloor': 1e-12, 'problem/cs2': 0.03,
                                        'problem/rot': 4.0}))
    for k, d, col in (('dE', b, 'Etot'), ('dLz', b, 'Lz'), ('dM', m, 'M')):
        out[k] = rel_drift(hst_col(os.path.join(d, 'mc.user.hst'), col))
    return out


# ---------------------------------------------------------------------------------------
# order of accuracy

def succ_orders(fields):
    """successive-difference relative L1 errors and orders of a list of arrays on the
    same grid (coarsest step first)."""
    e = [np.abs(fields[i] - fields[i + 1]).sum()/np.abs(fields[i + 1]).sum()
         for i in range(len(fields) - 1)]
    return e, [float(np.log2(e[i]/e[i + 1])) for i in range(len(e) - 1)]


def t_order_time(c, key=None, fine=0):
    """deck D (spherical shell, Marshak walls), dynamic gas (hllc, the production path;
    kinematic advect carries no IEN flux and no coordinate sources, an O(dt) term in T):
    time step halved 2 (quick) or 4 times at a fixed grid from deck D's dt/2 (dt itself
    is pre-asymptotic for the half-range flux's blend); successive orders of E, F_r and T
    (order2_: the pair before the last); the rungs run in parallel.  fine: that many
    rungs from dt 1/128 on (order_time itself 5, to 1/2048), also in --quick (orders
    2.00; 1.90-1.96 until deck D's rays had the moments' theta walls)."""
    if fine:
        dts = [0.0078125/2**k for k in range(fine)]
    else:
        dts = [0.0078125, 0.00390625, 0.001953125]
        dts = ([] if c.quick else [0.03125, 0.015625]) + dts
    dyn = {'time/evolution': 'dynamic', 'hydro/rsolver': 'hllc'}
    dirs = c.runs([('deckD.athinput', 'dt%g' % dt, dict(dyn, **dict(key or {}, **{
        'time/dt_fixed': dt})), {}) for dt in dts], at_once=5)
    return ladder_orders(dirs)


def ladder_orders(dirs, last=False):
    """order_time's successive differences and orders of a ladder's runs (last: of three,
    one order alone)"""
    S = {'E': [], 'F': [], 'T': []}
    for d in dirs:
        m, h = vett.last_bin(d, 'vet'), vett.last_bin(d, 'hydro_w')
        S['E'].append(m['vet_e'])
        S['F'].append(m['vet_f1'])
        S['T'].append(h['eint']/h['dens'])
    out = {}
    for k, v in S.items():
        e, p = succ_orders(v)
        out['err_' + k] = e
        out['order_' + k] = p
        if not last:
            out['order2_' + k] = p[-2]
    return out


def t_order_time_cells(c):
    """order_time's deck on 64 x 16 x 16 cells, where many crossings of the lines are
    shorter than c dt, one run of dt 1/256 to t = 0.5625: E and F_r of a phi row against
    the same lines' own run at dt 1/1024 with the old light held at every crossing
    (ray_lc_hold = 0): the error in time alone.  err_: relative L1; max_E: the worst cell;
    limits: twice a full store's own errors at dt 1/256 (err_E 1.51e-5, err_F 3.63e-5, max_E
    7.6e-5).  Values of the lag at points with a curve between them blew up here (max_E 0.96)
    and passed order_time; without the past velocity in the lag's source max_E is 3.3e-3.
    old_: against ref/order_time_cells.txt, the stored run of another set of lines (16 12)
    at dt 1/1024: NOT an exact solution.  It compares two sets of
    lines on this grid, whose difference is a hundred times the error in time: reported
    without a limit."""
    n = {'nx1': 64, 'nx2': 16, 'nx3': 16}
    o = {'%s/%s' % (b, k): v for b in ('mesh', 'meshblock') for k, v in n.items()}
    o.update({'time/evolution': 'dynamic', 'hydro/rsolver': 'hllc', 'time/tlim': 0.5625,
              'rad_vet/ray_lc': 'true', 'rad_vet/ray_lc_ang': 0.3})
    m, f = (vett.last_bin(d, 'vet') for d in c.runs([
        ('deckD.athinput', 'run', dict(o, **{'time/dt_fixed': 0.00390625}), {}),
        ('deckD.athinput', 'fine', dict(o, **{'time/dt_fixed': 0.0009765625,
                                              'rad_vet/ray_lc_hold': 0}), {})]))
    r = np.loadtxt(os.path.join(HERE, 'ref', 'order_time_cells.txt')).reshape(2, 8, 64)
    out = {}
    for k, v, old in (('E', 'vet_e', r[0]), ('F', 'vet_f1', r[1])):
        x, y = (np.asarray(a[v]).reshape(16, 16, 64)[0, ::2] for a in (m, f))
        for tag, y in (('', y), ('old_', old)):
            out[tag + 'err_' + k] = float(np.abs(x - y).sum()/np.abs(y).sum())
            if k == 'E':
                out[tag + 'max_E'] = float(np.abs(x/y - 1.0).max())
    return out


def t_lc_store(c):
    """lines with old light, gas in motion: 4 ranks against 1 where a batch's
    light takes less memory than the cells on their way between the ranks (order_time's
    deck, 0.5 M cells, ray_lc_store 0.001): largest difference of E, F_r"""
    n = {'nx1': (128, 64), 'nx2': (64, 32), 'nx3': (64, 32)}
    o = {'%s/%s' % (b, k): v[i] for i, b in enumerate(('mesh', 'meshblock'))
         for k, v in n.items()}
    m = [vett.last_bin(c.run('deckD.athinput', 'r%d' % r, dict(o, **{
        'mesh/layout_tile': 32, 'mesh/layout_tile_x1': 64, 'time/evolution': 'dynamic',
        'hydro/rsolver': 'hllc', 'time/dt_fixed': 0.00390625, 'time/tlim': 0.01171875,
        'rad_vet/ray_lc': 'true', 'rad_vet/ray_lc_ang': 0.3, 'rad_vet/ray_lc_old': 3,
        'rad_vet/ray_lc_leaves': 4, 'rad_vet/ray_lc_store': 0.001}), ranks=r), 'vet') for r in (1, 4)]
    x = [np.array([a['vet_e'], a['vet_f1']]) for a in m]
    return {'finite': bool(np.all(np.isfinite(x))), 'ranks': float(np.abs(x[0] - x[1]).max())}


def t_lc_edges(c):
    """a Cartesian box's lines at 45 degrees (ray_lc_npsi/4 odd: 20, 28, 44 azimuths) go from
    cell to cell through the edges, on crossings of length 0: with old light the first step's
    light could be 0/0 there, in the lag.  A glowing sphere in near-vacuum,
    3.3 light crossings, with the lag held in stretches and at every crossing (hold0): finite
    is whether every E, F is; steady the largest |E/E of the static lines - 1| at the end,
    where the lag has gone; base: the same with 24 azimuths, which cross no edge."""
    out, n = {'finite': True, 'steady': [], 'warnings': 0}, 16
    e1, g, fin = geotests.axes('radial'), 'rad_vet/ray_lc_', []
    sph = [(geotests.CENTRE - 0.18*e1, 0.11, 20.0, 1.0)]

    def run(tag, npsi, over):
        o = {g + 'nc': npsi//4, g + 'npsi': npsi, **over}
        e, d = geotests.objects(c, 'cart', '%s%d' % (tag, npsi), o, n, sph, 32)[1::3]
        m = vett.last_bin(d, 'vet')
        fin.append(m)
        out['warnings'] += warn(d)
        return e
    E = {npsi: [run(tag, npsi, over) for tag, over in (
        ('static', {g + 'old': 0}), ('held', {g + 'old': 3}),
        ('hold0', {g + 'hold': 0, g + 'old': 3}))] for npsi in (24, 20, 28, 44)}
    for npsi, (s, *r) in E.items():
        r = [float(np.abs(x/s - 1).max()) for x in r]
        if npsi == 24:
            out['base'] = max(r)
        else:
            out['steady'].append(max(r))
    out['finite'] = bool(all(np.isfinite(m[k]).all() for m in fin for k in ('vet_e', 'vet_f1')))
    return out


def t_lc_numbers(c):
    """the time term of the lines' walk for light and depths of every size, 0 and numbers
    below the floats' smallest full one too: how many combinations give no number.  (m35's
    vacuum met one, a held lag of 1e-38 where no light entered: no deck of a few cells did)"""
    d = c.run('deckD.athinput', 'run', {'problem/lc_numbers': 1, 'time/nlim': 0})
    m = re.search(r'LCNUMBERS LcCrossTime (\d+) LcOldMix (\d+)',
                  open(os.path.join(d, 'run.log')).read())
    return {'cross_time': int(m.group(1)), 'old_mix': int(m.group(2))}


CLOSURE_SETS = dict(num=('num', 'drag', 'key'), at_rest=('at_rest',), pulse=('pulse',),
                    end=('end',),
                    shock=('shock',), cs=('cs',), rst_sp=('rst_sp',),
                    rst_cs=('rst_cs',), rst_box=('rst_box',))


def t_closure(c, cl, which):
    """rad_vet/closure = m1 | fld, the comparison closures: tests of the rays' scheme with
    cl in their place; which: the parts, by their set in CLOSURE_SETS.  num: the closures'
    own identities (the half ranges against flux and tensor, one frame against another);
    at_rest: light at rest in gas of uniform speed .1 c stays so; pulse: a pulse in moving
    gas is the pulse at rest carried along; drag: moving_drag's oblique case, the spread
    and the way of a round pulse in gas at .3 c against the exact ones; shock: L1 against
    the exact Mach 2 shock; end: opaque gas (1000 deep a cell) in balance with a bath at
    each x1 end that crosses both at v = +- c/300, .1 and .9 cells a step, 5 steps, on a
    wedge, the cubed sphere and a box: the largest change of E and v (E: a fifth at .9
    cells a step, .3 with the rays' closure: a millionth of the gas's energy of motion);
    cs: energy, mass and the total L_z on the cubed sphere; rst_*: a run continued from a
    restart file written in its middle against the one that did not stop, bitwise, on the
    sphere, the cubed sphere and a box, each on 1 and 4 ranks; key: a key of the rays with
    them stops the run (1)."""
    def part(s, name, fn, over=None):
        s.dir, s.keys = os.path.join(s.top, name), dict(s.keys, **{'rad_vet/closure': cl},
                                                        **(over or {}))
        return {name + '_' + k: v for k, v in fn(s).items() if k in KEEP[name]}
    KEEP = dict(num=('h', 'k', 'boost', 'limiter'), at_rest=('dT', 'dE'),
                pulse=('L1_exact_moving', 'L1_exact_rest'),
                drag=('skew_par', 'skew_perp', 'skew_cross', 'skew_pos'),
                rst_sp=('files', '1', '4'), rst_cs=('files', '1', '4'),
                rst_box=('files', '1', '4'),
                shock=('L1_rho', 'L1_v', 'L1_Tg', 'L1_Tr', 'warnings'),
                cs=('dE', 'dM', 'dLz'), key=('refused',), end=('dE', 'dv'))

    def num(s):
        d = s.run('deckD.athinput', 'run', {'problem/local_numbers': 1, 'time/nlim': 0})
        m = re.search(r'LOCALNUMBERS h (\S+) k (\S+) boost (\S+) limiter (\S+)',
                      open(os.path.join(d, 'run.log')).read())
        return dict(zip(('h', 'k', 'boost', 'limiter'), map(float, m.groups())))

    def rst(s, grid):
        box = {'mesh/nx1': 32, 'mesh/nx2': 32, 'meshblock/nx1': 16, 'meshblock/nx2': 16,
               'mesh/layout_tile_x1': 16,
               'time/evolution': 'dynamic', 'hydro/rsolver': 'hllc',
               'rad_vet/gas_feedback': 'true', 'problem/pulse_1d': 'false',
               'problem/pulse_y0': 0.0, 'problem/pulse_width': 0.08, 'problem/gas_vx': 0.08,
               'problem/gas_vy': 0.06, 'time/tlim': 1.0e30, 'time/dt_fixed': 0.03}
        deck, o = dict(sp=('shell_sp.athinput', {'mesh/nx2': 16, 'mesh/nx3': 16}),
                       cs=('shell_cs.athinput', {}),
                       box=('rad_diffusion.athinput', box))[grid]
        q = s.par(*[lambda y, n=n: restart_pair(y, deck, 4, 2, o, ranks=n, sub='%d_' % n,
                                                apart=True) for n in (1, 4)])
        return {'1': q[0]['maxdiff'], '4': q[1]['maxdiff'],
                'files': min(x['files'] for x in q)}

    def end(s):
        n, v, q = 16, 10.0, {'dE': 0.0, 'dv': 0.0}
        o = dict(geotests.bath_keys('w60', n, 1000.0, 1000.5), **geotests.TIGHT)
        o.update({'time/nlim': 5, 'time/cfl_number': 1.0e6, 'rad_vet/c_light': 3000.0,
                  'rad_vet/implicit_cfl': -1.0, 'rad_vet/arad': 1.0e12,
                  'problem/gas_rho': 6700.0, 'rad_vet/kappa_p': 1000.0*2*n/6700.0,
                  'rad_vet/kappa_s': 0.0, 'rad_vet/gas_feedback': 'true',
                  'hydro/rsolver': 'hllc', 'output1/dcycle': 5, 'output4/file_type': 'bin',
                  'output4/variable': 'hydro_w', 'output4/bin_double': 'true',
                  'output4/dcycle': 5, 'output4/dt': 0.0})
        for d in '23':
            o.update({'mesh/nx' + d: 4, 'meshblock/nx' + d: 4})
        grids = {'sp': {'mesh/x2min': 1.5705463, 'mesh/x2max': 1.5710463,
                        'mesh/x3max': 5.0e-4},
                 'cs': dict(geotests.bath_keys('cs', n, 1000.0, 1000.5),
                            **{'mesh/nx2': 8, 'meshblock/nx2': 8, 'mesh/nx3': 8,
                               'meshblock/nx3': 8}),
                 'cart': {'mesh/use_spherical_polar': None, 'mesh/x1min': 0.0,
                          'mesh/x1max': 0.5, 'mesh/x2min': 0.0, 'mesh/x2max': 0.5,
                          'mesh/x3max': 0.5}}
        sp = [(g, u, f) for g in grids for u in (v, -v) for f in (0.1, 0.9)]
        ds = s.runs([('bath_uniform.athinput', '%s_%g_%g' % (g, u, f), dict(o, **dict(
            grids[g], **{'problem/gas_vr0': u, 'time/dt_fixed': f*0.5/n/v})), {})
                     for g, u, f in sp], s.jobs)
        for d, (g, u, f) in zip(ds, sp):
            e = vett.last_bin(d, 'vet')['vet_e']
            w = vett.last_bin(d, 'hydro_w')['velx']
            r = float(np.abs(e - 1.0).max()), float(np.abs(w/u - 1.0).max())
            print('%-5s v %5g  %g cells a step  dE %.3g dv %.3g' % (g, u, f, *r))
            q = {'dE': max(q['dE'], r[0]), 'dv': max(q['dv'], r[1])}
        return q

    def key(s):
        try:
            s.run('deckD.athinput', 'run', {'time/nlim': 0}, args=['rad_vet/ray_lc_ang=.3'],
                  wait=True)
        except RuntimeError:
            t = open(os.path.join(s.dir, 'run', 'run.log')).read()
            return dict(refused=int('has no meaning with closure = ' + cl in t))
        return dict(refused=0)
    # (at_rest: uniform, so few cells do, whose steps are longer)
    parts = [('num', num), ('at_rest', t_advect_uniform,
                            {'problem/pulse_v': 2.99792458e9, 'mesh/nx1': 16,
                             'meshblock/nx1': 16}),
             ('pulse', t_advect_pulse),
             ('drag', functools.partial(geotests.moving_drag, cases=('skew',))),
             ('shock', t_radshock, {'mesh/nx1': 128, 'meshblock/nx1': 128,
                                    'time/tlim': 1.0e-10}),
             ('cs', t_conservation_cs), ('key', key), ('end', end),
             *(('rst_' + g, functools.partial(rst, grid=g)) for g in ('sp', 'cs', 'box'))]
    out = {}
    for q in c.par(*[lambda s, p=p: part(s, *p) for p in parts
                    if p[0] in CLOSURE_SETS[which]]):
        out.update(q)
    return out


def t_order_steady(c, key=None):
    """order_time from ONE shared start: deck D, gas at T = (E/arad)^1/4 (gas_teq),
    dynamic gas (hllc), steady_init = given; the start is written as a restart file at
    t = 0 with dt 1/2048 (below every rung) and every rung (dt 1/32 ... 1/512 to t = 1)
    restarts from it, so the rungs share the initial state; the rays take the thermal
    source from cycle 0.  Successive orders of E, F_r and T.  Not steady_init = steady:
    its passes freeze the gas, so gas and radiation start out of thermal equilibrium and
    the rungs see an initial layer that SDIRK2 (stage order 1) resolves at first order
    (E orders 0.98 / 1.02 from a steady base, 2.00 / 2.00 from the given one).  Restarts
    themselves are exact (bitwise at an unchanged dt)."""
    o = {'problem/gas_teq': 'true', 'time/evolution': 'dynamic', 'hydro/rsolver': 'hllc',
         'rad_vet/steady_init': 'given'}
    s0 = c.run('deckD.athinput', 'start', dict(o, **dict(key or {}, **{
        'time/nlim': 0, 'time/dt_fixed': 0.00048828125, 'output9/file_type': 'rst',
        'output9/dt': 1.0e30})))
    rst = vett.glob_rst(s0)[-1]
    S = {'E': [], 'F': [], 'T': []}
    for dt in (0.03125, 0.015625, 0.0078125, 0.00390625, 0.001953125):
        d = c.run('deckD.athinput', 'dt%g' % dt, {'time/dt_fixed': dt, 'time/nlim': -1},
                  restart=os.path.abspath(rst))
        m, h = vett.last_bin(d, 'vet'), vett.last_bin(d, 'hydro_w')
        S['E'].append(m['vet_e'])
        S['F'].append(m['vet_f1'])
        S['T'].append(h['eint']/h['dens'])
    out = {}
    for k, v in S.items():
        e, p = succ_orders(v)
        out['err_' + k] = e
        out['order_' + k] = p
        out['order2_' + k] = p[-2]
    return out


def t_steady_dt(c):
    """the steady start (steady_init = steady) does not depend on the run's dt: the states
    at t = 0 of two fresh starts at dt 0.004 and 0.0005 on the three grids (the radiative
    envelope of wb_sp / wb_cs and its Cartesian twin).  maxrel_*: the largest difference
    of E, F, T and rho over each one's largest value; rst_*: that of everything in the
    two restart files (the rays, the face fluxes, the closure) but the dt they store and
    the 1e300 of unset times."""
    out, dirs = {}, []
    for g in ('cart', 'sp', 'cs'):
        o = dict(WB_LVL, **{'rad_vet/kappa_s': 10.0, 'mesh/layout_tile_x1': None,
                            'meshblock/nx1': 48, 'time/nlim': 0, 'time/tlim': 1e30,
                            'rad_vet/steady_init': 'steady', 'output3/file_type': 'bin',
                            'output3/bin_double': 'true', 'output3/dt': 1e30,
                            'output3/variable': 'vet', 'output9/file_type': 'rst',
                            'output9/dt': 1e30})
        if g == 'sp':
            o.update({'mesh/nx2': 8, 'meshblock/nx2': 8})
        d = c.runs([('rhse_%s.athinput' % g, '%s_%d' % (g, n),
                     dict(o, **{'time/dt_fixed': dt}), {})
                    for n, dt in enumerate((0.004, 0.0005))])
        dirs += d
        m, h = [[vett.last_bin(q, v) for q in d] for v in ('vet', 'hydro_w')]
        out['maxrel_' + g] = max(float(np.abs(x[0][k] - x[1][k]).max()/np.abs(
            x[0][k]).max()) for x, ks in ((m, ('vet_e', 'vet_f1')),
                                          (h, ('eint', 'dens'))) for k in ks)
        r = [open(vett.glob_rst(q)[-1], 'rb').read() for q in d]
        n = min(len(x) - x.index(b'<par_end>') for x in r)//8 - 64   # (from the end)
        r = [np.frombuffer(x[-8*n:]) for x in r]
        k = (np.abs(r[0]) < 1e200) & (np.abs(r[1]) < 1e200) & ~(
            (r[0] == 0.004) & (r[1] == 0.0005))
        out['rst_' + g] = float(np.abs(r[0] - r[1])[k].max()/np.abs(r[0][k]).max())
        out['rst_n_' + g] = int(k.sum())
    return dict(out, warnings=warn(*dirs))


def t_start_given(c):
    """a fresh start without a steady start (steady_init = given) under force_reference =
    wb_level on the three grids: its first step is redone (3 times), each redo with the
    reference of the one before.  The redo used to take back empty arrays (a segfault).
    restart_*: 6 steps straight against 3 + 3, the largest difference."""
    out = {}
    for g in ('cart', 'sp', 'cs'):
        o = dict(WB_LVL, **{'rad_vet/kappa_s': 10.0, 'mesh/layout_tile_x1': None,
                            'meshblock/nx1': 48, 'problem/rh_v1': 0.02,
                            'rad_vet/steady_init': 'given',
                            'rad_vet/closure_redo_min': 3, 'output1/dcycle': 1,
                            'output3/file_type': 'bin', 'output3/bin_double': 'true',
                            'output3/dt': 1e30, 'output3/variable': 'vet'})
        if g == 'sp':
            o.update({'mesh/nx2': 8, 'meshblock/nx2': 8})
        out['restart_' + g] = restart_pair(c, 'rhse_%s.athinput' % g, 6, 3, o,
                                           sub=g + '_')['maxdiff']
    return out


def t_order_steady_per(c):
    """order_steady with periodic theta walls for moments and rays, as the stars have
    them (lat_l2 = 2, a whole wave over the wedge: deck D's half wave jumps there)."""
    return t_order_steady(c, {
        'mesh/ix2_bc': 'periodic', 'mesh/ox2_bc': 'periodic', 'problem/lat_l2': 2.0})



def t_order_thin_shell(c):
    """order in time in optically THIN gas at the production's large steps: deck D at nx1
    64, 0.025 optical depths a cell.  dt 1/4 to t = 32 settles the start; from that one
    state t = 32 ... 64 with c dt / dr = 64, 32, 16, 8, successive differences of E, x1
    cells 4 - 59.  Plain arm: gas that cools with the light.  flux: gas held at its
    temperature (heat capacity 1e6 x), a real flux goes through, t 64 ... 192 (some faces
    at the inner wall carry c E, some are blended).  Periodic theta walls
    for rays and moments (the vacuum walls of the rays alone, as deck D had them: 1e-2 of
    error at every step)."""
    out = {}
    o = dict(TIGHT, **{'mesh/ix2_bc': 'periodic', 'mesh/ox2_bc': 'periodic'})
    arms, start = (('', 1.0e5, 2.0e-6, 32, 64), ('_flux', 1.0e11, 2.0e-12, 64, 192)), {}
    for tag, rho, kap, t0, t1 in arms:
        start[tag] = c.run('deckD.athinput', 'start' + tag, dict(o, **{
            'mesh/nx1': 64, 'meshblock/nx1': 64, 'problem/gas_teq': 'true',
            'problem/gas_temp': 1.0e-6, 'problem/gas_rho': rho, 'rad_vet/kappa_p': kap,
            'rad_vet/kappa_s': kap, 'rad_vet/arad': 1.0e23, 'rad_vet/implicit_cfl': 1.0e6,
            'rad_vet/rays_td_init': 'static', 'rad_vet/steady_init': 'given',
            'time/evolution': 'dynamic', 'hydro/rsolver': 'hllc', 'time/tlim': t0,
            'time/dt_fixed': 0.25, 'output9/file_type': 'rst', 'output9/dt': 1.0e30}))
    ds = {}
    for tag, rho, kap, t0, t1 in arms:
        rst = os.path.abspath(vett.glob_rst(start[tag])[-1])
        ds[tag] = c.runs([('', 'cfl%d%s' % (16*dt, tag), {
            'time/dt_fixed': dt, 'time/tlim': t1}, {'restart': rst})
            for dt in (4.0, 2.0, 1.0, 0.5)], at_once=4)
    for tag in ds:
        S = {'E': [], 'F': []}
        for d in ds[tag]:
            m = vett.last_bin(d, 'vet')
            S['E'].append(m['vet_e'][..., 4:60])
            S['F'].append(m['vet_f1'][..., 4:60])
        for k, v in S.items():
            out['err_' + k + tag], out['order_' + k + tag] = succ_orders(v)
    return out


def t_order_time_fine(c):
    """order_time: deck D, dynamic hllc, the fine ladder dt 1/128 ... 1/2048."""
    return t_order_time(c, fine=5)


def t_order_time_mixed(c):
    """order_time with scattering mixed in (kappa_s 0.2), dynamic gas: the gas
    temperature's order with a scattering share."""
    return t_order_time(c, {'rad_vet/kappa_s': 0.2})


def t_order_time_start(c):
    """order in time from a start with moving gas.  The first light, I^0, is made after the
    hydro's first update; made of the moved gas it was wrong by O(dt), and all that came
    after it with it.  sp: order_time_mixed's deck, every 4th row in theta a fifth as dense
    at an even T, so gas flows from the first step on (E 1.24 before).  cs: the envelope of
    rhse with a radial velocity, c = 2, one optical depth, light uniform at the start
    (steady_init = given); v_r (1.63 before).  cart: a smooth wave, 3 optical depths, c = 5,
    amplitude .2, its light near balance and nowhere above c E (E 1.51 before): the uniform
    light of rhse_cart sends fronts through the box, order 1.7 in E there."""
    o = {'time/evolution': 'dynamic', 'hydro/rsolver': 'hllc', 'rad_vet/kappa_s': 0.2,
         'problem/rho_step_lat': 0.2, 'problem/rho_step_dir': 2, 'problem/rho_step_n': 4}
    e = dict(WB_LVL, **dict(TIGHT, **{
        'mesh/layout_tile_x1': None, 'meshblock/nx1': 48, 'rad_vet/kappa_s': 1.0,
        'rad_vet/c_light': 2.0, 'rad_vet/steady_init': None, 'rad_vet/ray_lc_hold': 0,
        'problem/rh_v1': 0.1, 'time/tlim': 0.064, 'output3/file_type': 'bin',
        'output3/bin_double': 'true', 'output3/dt': 1e30, 'output3/variable': 'vet'}))
    w = dict(TIGHT, **{
        'mesh/nx1': 32, 'meshblock/nx1': 32, 'hydro/rsolver': 'hllc', 'time/tlim': 0.1,
        'time/cfl_number': 10.0, 'rad_vet/c_light': 5.0, 'rad_vet/kappa_p': 3.0,
        'rad_vet/kappa_f': 3.0, 'rad_vet/implicit_cfl': -1.0, 'rad_vet/ray_lc_hold': 0,
        'problem/radwave_eig': 'false', 'problem/radwave_amp': 0.2})
    sets = [('sp', 'deckD.athinput', o, 1.0/64), ('cart', 'wave_cart.athinput', w, 1.0/320),
            ('cs', 'rhse_cs.athinput', e, 0.002)]
    dirs = c.runs([(deck, '%s_%d' % (g, n), dict(k, **{'time/dt_fixed': dt/2**n}), {})
                   for n in (2, 1, 0) for g, deck, k, dt in sets], at_once=5)
    out = {}
    for q, (g, _, _, _) in enumerate(sets):
        ds = dirs[q::3][::-1]
        if g == 'sp':
            out['order_E_sp'] = ladder_orders(ds, last=True)['order_E'][0]
        if g == 'cart':
            for k, v in (('E', 'vet_e'), ('F', 'vet_f1')):
                out['order_%s_cart' % k] = succ_orders(
                    [vett.last_bin(d, 'vet')[v] for d in ds])[1][0]
        if g != 'sp':
            out['order_v_' + g] = succ_orders(
                [vett.last_bin(d, 'hydro_w')['velx'] for d in ds])[1][0]
    return out


def t_order_time_wave_cs(c):
    """order in time of gas, light and flux on the cube, one optical depth a wavelength.
    A closed shell at even T and even light with the density 1 + .1 cos(angle to a cube
    edge): the gas starts to fall sideways, over the panels' seams, and carries its light
    with it.  P_rad/P_gas 1, c 8 times the sound speed, t = .24 (.07 of a period), dt
    .004, .002, .001.  A build from before the first light was made of the gas at t = 0
    gives E 1.1, F 1.0, v 1.0; order_time_start sees that on the cube in v_r alone."""
    o = dict(FEW, **{
        'rad_vet/newton_acc': 1e-11,
        'mesh/nx1': 4, 'meshblock/nx1': 4, 'mesh/x1min': 0.8, 'mesh/x1max': 1.2,
        'mesh/layout_tile': 4, 'time/evolution': 'dynamic', 'time/nlim': -1,
        'time/tlim': 0.24, 'rad_vet/kappa_p': 0.225, 'rad_vet/kappa_f': 0.225,
        'rad_vet/kappa_s': 0.0, 'rad_vet/arad': 3.0, 'rad_vet/implicit_cfl': -1.0,
        'problem/gas_temp': 1.0, 'problem/e_out': 3.0, 'problem/e_amp': 0.0,
        'problem/lat_amp': 0.0, 'problem/gas_rot': 0.0, 'problem/gas_vr': 0.0,
        'problem/rho_lat_amp': 0.1, 'output2/variable': 'hydro_w', 'output3/dt': 1.0})
    dirs = c.runs([('shell_cs.athinput', 'dt%d' % n, dict(o, **{
        'time/dt_fixed': 0.004/2**n}), {}) for n in (2, 1, 0)], at_once=3)[::-1]
    m = [vett.last_bin(d, 'vet') for d in dirs]
    h = [vett.last_bin(d, 'hydro_w') for d in dirs]
    q = {'rho': [x['dens'] for x in h], 'T': [x['eint']/x['dens'] for x in h],
         'v': [np.stack([x['vely'], x['velz']]) for x in h], 'E': [x['vet_e'] for x in m],
         'F': [np.stack([x['vet_f2'], x['vet_f3']]) for x in m]}
    out = {'warnings': warn(*dirs)}
    for k, v in q.items():
        e, p = succ_orders(v)
        out['order_' + k] = p[0]
        # the finer pair's difference over the wave's own size
        wave = v[-1] - (v[-1].mean() if k in ('rho', 'T', 'E') else 0.0)
        out['err_' + k] = e[1]*float(np.abs(v[-1]).sum()/np.abs(wave).sum())
    return out


def t_order_fref(c):
    """order in time of the reference force (force_reference = wb_level) on the three
    grids: the radiative envelope of wb_sp / wb_cs (and its Cartesian twin, 10 optical
    depths, scattering only), moved by the radial velocity rh_v1 sin^3.  Each rung starts
    from one restart file, 16 steps of dt 0.004 past t = 0 (the first step of a start at
    rest has an error of its own), and runs 0.064 on with dt 0.004, 0.002, 0.001;
    successive differences.  Without exchange the reference's work is all that E takes
    from the moving gas.  The file's reference is for dt 0.004: the finer rungs must make
    their own.  cart starts at step 96: at 16 its light still settles (about 190 steps to
    cross; order_E 1.70 there, 2.08 from 96).  sp holds the old light at every crossing
    (ray_lc_hold = 0): c dt is 7.7, 3.8, 1.9 cells here, so the stretches of the held
    light round to whole cells (1.34, 2.06 without them)."""
    o = dict(WB_LVL, **dict(TIGHT, **{
        'mesh/layout_tile_x1': None, 'meshblock/nx1': 48, 'rad_vet/kappa_s': 10.0,
        'problem/rh_v1': 0.02, 'time/tlim': 1e30, 'output3/file_type': 'bin',
        'output3/bin_double': 'true', 'output3/dt': 1e30, 'output3/variable': 'vet',
        'output9/file_type': 'rst', 'output9/dcycle': 16, 'time/dt_fixed': 0.004,
        'time/nlim': 16}))
    sp = {'mesh/nx2': 8, 'meshblock/nx2': 8}
    sets = [(g, '') for g in ('cart', 'sp', 'cs')]
    n0 = {'cart': 96, 'sp': 16, 'cs': 16}
    sp['rad_vet/ray_lc_hold'] = 0
    first = c.runs([('rhse_%s.athinput' % g, '%s%s_start' % (g, a), dict(
        o, **dict({'time/nlim': n0[g], 'output9/dcycle': n0[g]},
                  **(sp if g == 'sp' else {}))), {}) for g, a in sets], at_once=6)
    rst = [os.path.abspath(vett.glob_rst(d)[-1]) for d in first]
    jobs = [(n, q) for q in range(len(sets)) for n in range(3)]
    dirs = c.runs([('rhse_%s.athinput' % sets[q][0], '%s%s_%d' % (*sets[q], n), {
        'time/dt_fixed': 0.004/2**n, 'time/nlim': n0[sets[q][0]] + 16*2**n,
        'output9/dcycle': 100000}, {
            'restart': rst[q]}) for n, q in jobs], at_once=6)
    out = {'warnings': warn(*first, *dirs)}
    for q, (g, a) in enumerate(sets):
        h = [vett.last_bin(d, 'hydro_w') for d in dirs[3*q:3*q + 3]]
        m = [vett.last_bin(d, 'vet')['vet_e'] for d in dirs[3*q:3*q + 3]]
        e, p = succ_orders(m)
        out['err_E_' + g + a], out['order_E_' + g + a] = e[0], p[0]
        if not a:
            out['order_T_' + g] = succ_orders([x['eint']/x['dens'] for x in h])[1][0]
            out['order_v_' + g] = succ_orders([x['velx'] for x in h])[1][0]
    return out


def t_order_time_mid(c):
    """order_time on deck D at kappa_s 0.8 (sp + GD rays): the same orders and bounds
    (time is second order everywhere).  INTERMEDIATE regime, not thick: chi = rho
    kappa_s = 8, a radial cell is 1.0 / 0.5 / 0.25 optical depths at nx1 32 / 64 / 128.
    Dynamic gas (hllc, the production path): the radiation pushes deck D's gas to |v| ~
    0.05, and kinematic advect carries density and momentum but no IEN flux, which
    leaves an O(dt) term in T (T 2.05/1.78/1.51 kinematic, 2.01/2.01/2.01 dynamic)."""
    return t_order_time(c, {'rad_vet/kappa_s': 0.8, 'time/evolution': 'dynamic',
                            'hydro/rsolver': 'hllc'})


def t_order_time_w(c):
    """order_time_mid's deck (kappa_s 0.8, dynamic gas) with the weight w of the kinetic
    share HELD at 0, 0.3 and 1 in every face (its own value is 0 there, so order_time_mid
    does not see the kinetic share), and natural between 0 and 1 (wn: thresholds 0, 0.3),
    where w moves with the light and the gas.  w = smoothstep((g - c0)/(c1 - c0)), g in 0
    ... 1: thresholds far outside hold it.  dt 1/128 ... 1/1024 to t = 1/2; cycles:
    the rungs whose cycle count is not 1/(2 dt) (an extra rounding step spoils the last
    orders).  Few lines: the order in time is that of one set of lines, whichever it is.
    A wrong stage weight (1 %) gives the same orders with 8 lines and with all, 1.7 and
    1.55 (over the whole time 1.6 and 1.4): the bound is 1.9.  --jobs runs at once."""
    dts = [0.0078125/2**k for k in range(4)]
    ds = c.runs([('deckD.athinput', '%s_dt%g' % (tag, dt), dict(FEW_ALL, **{
        'time/evolution': 'dynamic', 'hydro/rsolver': 'hllc', 'rad_vet/kappa_s': 0.8,
        'rad_vet/closure_w_c0': w[0], 'rad_vet/closure_w_c1': w[1],
        'time/tlim': 0.5, 'time/dt_fixed': dt}), {}) for dt in reversed(dts)
        for tag, w in geotests.HOLD.items()], c.jobs)
    out = {'cycles': sum(vett.last_bin(d, 'vet')['cycle'] != round(0.5/dt) for d, dt in
                         zip(ds, np.repeat(dts[::-1], len(geotests.HOLD))))}
    for i, tag in enumerate(geotests.HOLD):
        out.update({'%s_%s' % (k, tag): v for k, v in ladder_orders(
            ds[i::len(geotests.HOLD)][::-1]).items() if not k.startswith('order2')})
    return out


def t_order_space_d(c, ks):
    """SPACE ladder on deck D (sp shell, Marshak walls, 3-D): nx1 32, 64, 128 with nx2 =
    nx3 = nx1/4 (one MeshBlock), periodic theta, lat_amp 0, dynamic gas (hllc), dt fixed
    1/128 on every level (its time error cancels in the differences), kappa_s = ks; each
    level against the next finer one restricted 2:1 in r, theta and phi;
    successive orders of E, F_r, T, and F_theta (reported only: its exact value is 0
    here, so it is noise around zero)."""
    o = {'mesh/ix2_bc': 'periodic', 'mesh/ox2_bc': 'periodic',
         'problem/lat_amp': 0.0, 'rad_vet/kappa_s': ks, 'time/evolution': 'dynamic',
         'hydro/rsolver': 'hllc', 'rad_vet/gas_feedback': 'true',
         'time/dt_fixed': 0.0078125}
    S = {'E': [], 'F': [], 'T': [], 'Fth': []}
    for n in (32, 64, 128):
        m = n//4
        d = c.run('deckD.athinput', 'n%d' % n, dict(o, **{
            'mesh/nx1': n, 'meshblock/nx1': n, 'mesh/nx2': m, 'mesh/nx3': m,
            'meshblock/nx2': m, 'meshblock/nx3': m, 'mesh/layout_tile': m}))
        v, h = vett.last_bin(d, 'vet'), vett.last_bin(d, 'hydro_w')
        S['E'].append(v['vet_e'])
        S['F'].append(v['vet_f1'])
        S['Fth'].append(v['vet_f2'])
        S['T'].append(h['eint']/h['dens'])

    def restrict(f):
        f = 0.5*(f[..., 0::2] + f[..., 1::2])
        f = 0.5*(f[:, 0::2, :] + f[:, 1::2, :])
        return 0.5*(f[0::2] + f[1::2])
    out = {}
    for k, v in S.items():
        f = [restrict(x) for x in v[1:]]
        e = [float(np.abs(v[i] - f[i]).sum()/np.abs(f[i]).sum()) for i in range(len(f))]
        out['err_' + k] = e
        out['order_' + k] = [float(np.log2(e[i]/e[i + 1])) for i in range(len(e) - 1)]
    return out


def t_order_thick(c):
    """space order in the optically THICK regime (second order in space where thick):
    deck D at kappa_s 8, chi = 80, a radial cell 10 / 5 / 2.5 optical depths at nx1 32 /
    64 / 128 (t_order_space_d): E 2.26, F 2.08, T 2.20."""
    return t_order_space_d(c, 8.0)


def t_order_space_mid(c):
    """space order in the INTERMEDIATE regime: deck D at kappa_s 0.8, a radial cell 1.0 /
    0.5 / 0.25 optical depths (t_order_space_d); the rays' footprint sets the order here
    and first order is acceptable outside thick gas."""
    return t_order_space_d(c, 0.8)


def coarsen(a):
    """average pairs of cells along x1 (the last axis)."""
    return 0.5*(a[..., 0::2] + a[..., 1::2])


def t_order_stiff(c, key=None):
    """linear radiation-acoustic wave in the trapped regime (P_rad/P_gas 1, x = 100; 32
    cells, one period, tight solves), time step T/64 ... T/512: the stiff exchange of
    sdirk2 converges at second order."""
    cl, n = 1.0e3, 32
    ceq = vett.radwave_root(1.0, 1.0, cl)[3]
    kap = 100.0*cl*n/ceq
    w, ar, eig, _ = vett.radwave_root(1.0, kap, cl)
    tl = 2.0*np.pi/w.real
    o = {'mesh/nx1': n, 'meshblock/nx1': n, 'time/cfl_number': 10.0, 'time/tlim': tl,
         'hydro/rad_signal_speed': 'true', 'hydro/rad_signal_speed_diff': 'true',
         'rad_vet/c_light': cl, 'rad_vet/arad': ar, 'rad_vet/implicit_cfl': -1.0,
         **TIGHT}
    o.update({'rad_vet/kappa_' + s: kap for s in 'pef'},
             **(key or {'rad_vet/advect_face': 'mean'}))
    o.update({'problem/' + k: v for k, v in eig.items()})
    S = {'E': [], 'v': []}
    for d in c.runs([('wave_cart.athinput', 'T%d' % m, dict(o, **{
            'time/dt_fixed': tl/m}), {}) for m in (512, 256, 128, 64)], c.jobs)[::-1]:
        S['E'].append(vett.last_bin(d, 'vet')['vet_e'])
        S['v'].append(vett.last_bin(d, 'hydro_w')['velx'])
    out = {}
    for k, v in S.items():
        out['err_' + k], out['order_' + k] = succ_orders(v)
        out['order2_' + k] = out['order_' + k][-2]
    return out


def t_order_space(c):
    """linear radiation-hydro wave (Cartesian, periodic, kappa 0.1 per unit length): grid
    and time step refined together; orders of successive differences of E and v."""
    ns = [16, 32, 64, 128]
    sol = {'E': [], 'v': []}
    for n in ns:
        d = c.run('wave_cart.athinput', 'N%d' % n, {'mesh/nx1': n, 'meshblock/nx1': n})
        m, h = vett.last_bin(d, 'vet'), vett.last_bin(d, 'hydro_w')
        sol['E'].append(m['vet_e'].mean(axis=(0, 1)))
        sol['v'].append(h['velx'].mean(axis=(0, 1)))
    out = {}
    for k, v in sol.items():
        # each level on the next coarser grid: differences of neighbouring levels
        e = []
        for i in range(len(v) - 1):
            f = coarsen(v[i + 1])
            e.append(float(np.abs(v[i] - f).sum()/np.abs(f - f.mean()).sum()))
        out['err_' + k] = e
        out['order_' + k] = [float(np.log2(e[i]/e[i + 1])) for i in range(len(e) - 1)]
    return out


def t_acc_long_step(c):
    """rad_vet/newton_acc 1e-12 in a long step: a sound wave three optical depths long, c
    14000 sound speeds, 32 cells, light crosses the box 135 times a step.  A row's diagonal
    is 3e4 E there: its round-off lies above 1e-12 of the row's other terms, and a solve
    asked for less ran to its last iteration in all 200 passes.  2 steps; warnings: solves
    that did not end."""
    d = c.run('wave_cart.athinput', 'run', {
        'mesh/nx1': 32, 'meshblock/nx1': 32, 'time/nlim': 2, 'time/cfl_number': 10.0,
        'time/dt_fixed': 0.009615, 'rad_vet/implicit_cfl': -1.0, 'rad_vet/arad': 3.0,
        'rad_vet/c_light': 14000.0, 'rad_vet/kappa_p': 3.0, 'rad_vet/newton_acc': 1e-12,
        'problem/radwave_eig': 'false'})
    return {'warnings': warn(d)}


# ---------------------------------------------------------------------------------------
# literature tests with reference solutions

def t_nlte(c, eps_tag, deck, over=None):
    """two-level-atom NLTE atmosphere (e.g. Jiang 2021 sec. 4.5): J against the exact
    transport solution of the same atmosphere, L1 over 1e-3 < tau < 1e5."""
    d = c.run(deck, 'run', over)
    m = vett.last_bin(d, 'vet')
    x1 = vett.cell_centres(d)[0]
    E = m['vet_e'].mean(axis=(0, 1))
    tau = 1.0e-3*(np.exp(10.0 - x1) - 1.0)
    t, J = np.loadtxt(os.path.join(HERE, 'ref', 'nlte_exact_eps%s.txt' % eps_tag)).T
    s = (tau > 1e-3) & (tau < 1e5)
    ex = np.interp(np.log(tau[s]), np.log(t), J)
    return dict(L1=float(np.abs(E[s] - ex).sum()/ex.sum()))


def t_nlte_eps1e_1(c):
    # (the error is the lines' angle, second order: 1.82e-4, 4.45e-5, 1.13e-5 at .3, .15,
    # .075; not the cells, not the steps)
    return t_nlte(c, '1e-1', 'nlte_eps1e-1.athinput', {'rad_vet/ray_lc_ang': 0.15})


def t_nlte_eps1e_4(c):
    return t_nlte(c, '1e-4', 'nlte_eps1e-4.athinput')


def relax_errors(d):
    """(max |T/T_exact - 1|, max total-energy drift) over the dumps after t = 0 of a
    uniform relaxation run d (vet_test = equil) against the exact ODE."""
    p = vett.parse_deck_text(open(os.path.join(d, 'in.athinput')).read())
    cl, ka = float(p['rad_vet']['c_light']), float(p['rad_vet']['kappa_p'])
    arad = float(p['rad_vet']['arad'])
    rho, gm1 = float(p['problem']['gas_rho']), float(p['hydro']['gamma']) - 1.0
    T0, E0 = float(p['problem']['gas_eint'])*gm1/rho, float(p['problem']['e_rad'])
    tot = rho*T0/gm1 + E0
    errT = errE = 0.0
    for fm, fh in list(vett.pairs(vett.bins(d, 'vet'), vett.bins(d, 'hydro_w')))[1:]:
        m, h = vett.read_bin(fm), vett.read_bin(fh)
        Tex = vett.relax_ode(T0, tot, rho, gm1, cl*ka*rho, m['time'], arad=arad)
        T = (h['eint']*gm1/h['dens']).mean()
        errT = max(errT, abs(T/Tex - 1.0))
        errE = max(errE, abs(m['vet_e'].mean() + rho*T/gm1 - tot)/tot)
    return float(errT), float(errE)


def t_thermal_eq(c):
    """uniform gas + radiation out of equilibrium relax at constant total energy
    (e.g. Jiang 2021 sec. 4.1), dt resolving the relaxation time (~3e-6): T(t) against
    the exact ODE at two time steps and the order of its error."""
    out = {}
    for tag, dt in (('h', 2.5e-7), ('h2', 1.25e-7)):
        d = c.run('thermal_eq.athinput', 'dt' + tag, {'time/dt_fixed': dt})
        out['errT_' + tag], out['dEtot_' + tag] = relax_errors(d)
    out['order'] = float(np.log2(out['errT_h']/out['errT_h2']))
    return out


def t_mhd_equil(c):
    """the relaxing uniform box with <mhd>, eos = general and a uniform field, every other
    <mhd> key at its fresh default, 10 cycles: it starts, gas + radiation energy (dEtot)
    and the field (dB) stay.  merge_lat_rc (hydro only) is FATAL under <mhd>; named:
    dfloor_flux_limit, floorcap_rho and dt_floor_courant run (rc 0)."""
    d = c.run('mhd_equil.athinput', 'run')
    dE = dB = 0.0
    e0 = 101.5   # e_rad + gas_eint
    for fm, fw in vett.pairs(vett.bins(d, 'vet'), vett.bins(d, 'mhd_w_bcc')):
        m, w = vett.read_bin(fm), vett.read_bin(fw)
        dE = max(dE, abs((m['vet_e'] + w['eint']).mean()/e0 - 1.0))
        dB = max(dB, max(np.abs(w['bcc%d' % q] - b).max()
                         for q, b in ((1, 3.0), (2, 2.0), (3, 1.0))))
    out = dict(dEtot=float(dE), dB=float(dB), fatal=0,
               moved=float(abs(m['vet_e'].mean()/100.0 - 1.0)),
               warnings=warn(d))
    try:
        c.run('mhd_equil.athinput', 'merge_lat_rc', {'mhd/merge_lat_rc': '0.5'}, wait=True)
    except RuntimeError:
        log = open(os.path.join(c.dir, 'merge_lat_rc', 'run.log')).read()
        out['fatal'] += int('merge_lat_rc' in log and 'hydro only' in log)
    out['named'] = 0
    for s, o in (('dfl', {'mhd/dfloor_flux_limit': 'true'}),
                 ('fcap', {'rad_vet/floorcap_rho': 1e-3, 'mhd/dt_floor_courant': 0.6})):
        c.run('mhd_equil.athinput', s, o)
        out['named'] += 1
    return out


def divb_max(d):
    """largest |div B| of the dumps of a run"""
    return float(max(np.abs(vett.read_bin(f)['divb']).max()
                     for f in vett.bins(d, 'mhd_divb')))


def cs_geom(d):
    """cubed-sphere cell geometry of a one-MeshBlock-per-panel deck (uniform radial grid):
    cos_cell, sin_cell (n2, n3), dx1, dx2, dx3 (n3, n2, n1) as coordinates.cpp forms
    them"""
    m = vett.parse_deck_text(open(os.path.join(d, 'in.athinput')).read())['mesh']
    n1, n2, n3 = (int(m['nx%d' % q]) for q in (1, 2, 3))
    rf = np.linspace(float(m['x1min']), float(m['x1max']), n1 + 1)
    q = rf[:-1]/rf[1:]
    rc = 0.25*(q*q + 1.0)/((q*q + q + 1.0)/3.0)*(rf[1:] + rf[:-1])
    af = np.tan(0.25*np.pi*np.linspace(-1.0, 1.0, n2 + 1))
    ac = np.tan(0.25*np.pi*0.5*(np.linspace(-1.0, 1.0, n2 + 1)[1:] +
                                np.linspace(-1.0, 1.0, n2 + 1)[:-1]))
    x, y = ac[None, :], ac[:, None]   # [k, j]: x = tan(xi_j), y = tan(eta_k)
    c = -x*y/(np.sqrt(1 + x*x)*np.sqrt(1 + y*y))
    s = np.sqrt(1 + x*x + y*y)/(np.sqrt(1 + x*x)*np.sqrt(1 + y*y))
    xl, xr = af[None, :-1], af[None, 1:]
    yl, yr = af[:-1, None], af[1:, None]
    dxi = np.arccos((1 + xl*xr + y*y)/np.sqrt(1 + xl*xl + y*y)/np.sqrt(1 + xr*xr + y*y))
    det = np.arccos((1 + x*x + yl*yr)/np.sqrt(1 + x*x + yl*yl)/np.sqrt(1 + x*x + yr*yr))
    sh = (n3, n2, n1)
    return (c, s, np.broadcast_to(rf[1:] - rf[:-1], sh), rc[None, None, :]*dxi[:, :,
                                                                               None],
            rc[None, None, :]*det[:, :, None])


def fast(d, p, g, bn, b2):
    """fast magnetosonic speed, normal field bn, total |B|^2 b2"""
    a2 = g*p/d
    return np.sqrt(0.5*(a2 + b2/d + np.sqrt((a2 + b2/d)**2 - 4.0*a2*bn*bn/d)))


def t_mhd_cs_metric(c):
    """<mhd> on the cubed sphere against the metric (mhd_noise: covariant momentum,
    face-normal B, cos_cell up to 0.5): (va) the Alfven floor valfven_max active in
    about half the cells: rho >= |B|^2/v_A,max^2 of the orthonormal bcc in every cell
    (under) and = in the floored ones; (dt) the first time step against the exact fast
    speeds h_d/(|v^d| + c_f(B.nhat_d)/s) (x2: B.nhat_xi = s by - c bz); (ledger) 8 cycles
    with the pressure and density floors firing (and the same for <hydro>, fofc_cs, the
    default floor kernel): the mass and energy change of the closed shell = the booked
    'EOS floors' line (to its 7 printed digits)."""
    base = {'mhd/eta_ohm_const': 0.0, 'mhd/eta_ad': 0.0}   # (no diffusion dt)
    out = {}
    va = 0.05
    d = c.run('mhd_noise.athinput', 'va', dict(base, **{'mhd/valfven_max_cgs': va,
                                                        'time/nlim': 0}))
    w = vett.read_bin(vett.bins(d, 'mhd_w_bcc')[0])
    r = w['dens']*va*va/(w['bcc1']**2 + w['bcc2']**2 + w['bcc3']**2)
    out['va_under'] = float(max(0.0, (1.0 - r).max()))
    out['va_floored'] = int((r < 1.0 + 1e-9).sum())
    d = c.run('mhd_noise.athinput', 'dt', dict(base, **{'time/nlim': 1}))
    w = vett.read_bin(vett.bins(d, 'mhd_w_bcc')[0])
    cc, ss, h1, h2, h3 = cs_geom(d)
    cc, ss = np.tile(cc, (6, 1))[:, :, None], np.tile(ss, (6, 1))[:, :, None]
    h1, h2, h3 = (np.tile(h, (6, 1, 1)) for h in (h1, h2, h3))
    dd, pp, g = w['dens'], (5.0/3.0 - 1.0)*w['eint'], 5.0/3.0
    bx, by, bz = w['bcc1'], w['bcc2'], w['bcc3']
    b2 = bx*bx + by*by + bz*bz
    q = np.minimum(np.minimum(h1/(np.abs(w['velx']) + fast(dd, pp, g, bx, b2)),
                              h2/(np.abs(w['vely']) + fast(dd, pp, g, ss*by - cc*bz,
                                                           b2)/ss)),
                   h3/(np.abs(w['velz']) + fast(dd, pp, g, bz, b2)/ss))
    cfl = float(vett.parse_deck_text(open(os.path.join(d, 'in.athinput')).read())
                ['time']['cfl_number'])
    out['dt_err'] = float(abs(hst_col(os.path.join(d, 'mn.mhd.hst'),
                                      'dt')[0]/(cfl*q.min())
                              - 1.0))

    def ledger(deck, blk, bn, tag, extra):
        """8 cycles with the pressure floor firing: dM, dE of the closed shell against
        the booked change (the line counts the start-up conversion too: its own run)"""
        res = []
        for sub, n in ((tag + '0', 0), (tag, 8)):
            o = dict(extra, **{blk + '/pfloor': 0.45, 'time/nlim': n})
            dd = c.run(deck, sub, o)
            log = open(os.path.join(dd, 'run.log')).read()
            f = re.search(r'EOS floors.*mass created x vol=(\S+) energy created x '
                          r'vol=(\S+)', log)
            res.append((dd, float(f.group(1)), float(f.group(2)), vett.warnings(log)))
        (_, m0, e0, w0), (dd, m8, e8, w8) = res
        u = os.path.join(dd, bn + '.user.hst')
        m, e = hst_col(u, 'M'), hst_col(u, 'Etot')
        # (relative to the measured change: the line prints 7 digits)
        out[tag + '_dM'] = float(abs(m[-1] - m[0] - (m8 - m0))/abs(m[-1] - m[0]))
        out[tag + '_dE'] = float(abs(e[-1] - e[0] - (e8 - e0))/abs(e[-1] - e[0]))
        out[tag + '_floorE'] = float(abs(e8 - e0)/abs(e[0]))
        out['warnings'] = out.get('warnings', 0) + w0 + w8
    ledger('mhd_noise.athinput', 'mhd', 'mn', 'led', base)
    ledger('fofc_cs.athinput', 'hydro', 'mc', 'hled', {})
    return out


def t_mhd_cs_turn(c):
    """No panel, no direction of a panel and no end of its edges is preferred by <mhd>:
    the closed shell of mhd_vet (PLM, Ohmic and ambipolar diffusion, light), all of it
    about (1, 1, 0), after two cycles against itself after half a turn about that axis,
    which swaps panels, xi with eta and the ends of their edges (half_turn).  fofc: GS07
    with cells that fell to first order; gs07: GS07 without FOFC in gas of one
    density, whose mass flux is zero at many faces; uct: UCT with the shared seam; own:
    UCT with each panel's own seam EMFs."""
    o = dict(CS_SYM, **{'time/nlim': 2, 'mesh/nx2': 16, 'mesh/nx3': 16,
                        'meshblock/nx2': 16, 'meshblock/nx3': 16})
    uct = {'mhd/fofc': 'false', 'mhd/emf_scheme': 'uct_hlld'}
    deck = 'mhd_shell_cs.athinput'
    d = c.runs([(deck, 'fofc', dict(o, **{'mhd/fofc': 'true', 'mhd/dfloor': 0.9,
                                        'problem/rho_lat_amp': 0.4}), {}),
                (deck, 'gs07', dict(o, **{'mhd/fofc': 'false', 'mhd/emf_scheme': 'gs07'}),
                 {}),
                (deck, 'uct', dict(o, **uct), {}),
                (deck, 'own', dict(o, **dict(uct, **{'mhd/cs_seam_mhd': 'none'})), {})])
    out = {'turn_' + os.path.basename(x): half_turn(x, True) for x in d}
    return dict(out, fo_fofc=fofc_cells(d[0]), warnings=sum(warn(x) for x in d))


MHD_SP = {'mesh/use_cubed_sphere': 'false', 'mesh/use_spherical_polar': 'true',
          'mesh/x2min': 0.6, 'mesh/x2max': 2.2, 'mesh/x3min': 0.0,
          'mesh/x3max': 2.0943951023931953, 'mesh/ix2_bc': 'reflect',
          'mesh/ox2_bc': 'reflect', 'mesh/ix3_bc': 'periodic', 'mesh/ox3_bc': 'periodic'}
MHD_CT = {'mesh/use_cubed_sphere': 'false', 'mhd/am_transport': 'false',
          'mesh/x1min': 0.0, 'mesh/x1max': 1.5, 'mesh/x2min': 0.0, 'mesh/x3min': 0.0,
          'problem/bnoise': 0.01}
MHD_CT.update({'mesh/%sx%d_bc' % (s, n): 'periodic' for s in 'io' for n in (1, 2, 3)})


def t_mhd_layout(c):
    """<mhd> with FOFC (the density floor acts), Ohmic and ambipolar diffusion and the
    GS07 EMF on the cubed sphere, a spherical-polar wedge and a Cartesian box, 8 cycles:
    one MeshBlock (per panel) vs 2 along x1 (_r2) and 2 x 2 (_mb22), 2 MPI ranks and
    restart (4 + 4 cycles) of the 2 x 2 run; E and L_z (box: momentum) drifts and div
    B."""
    mb = {'meshblock/nx2': 8, 'meshblock/nx3': 8}
    deck = 'mhd_noise.athinput'
    out = {}

    def diff(x, y):
        return max(vett._bin_diff(p, q)[0]
                   for p, q in vett.pairs(vett.bins(x, 'mhd_w_bcc'),
                                          vett.bins(y, 'mhd_w_bcc')))
    for g, o in (('cs', {}), ('sp', MHD_SP), ('ct', MHD_CT)):
        a = c.run(deck, g, o)
        b = c.run(deck, g + '_mb22', dict(o, **mb))
        out[g + '_r2'] = diff(a, c.run(deck, g + '_r2', dict(o, **{'meshblock/nx1': 12})))
        out[g + '_mb22'] = diff(a, b)
        out[g + '_ranks'] = diff(b, c.run(deck, g + '_mpi', dict(o, **mb), ranks=2))
        os.makedirs(os.path.join(c.dir, g + '_rst'), exist_ok=True)
        sub = copy.copy(c)
        sub.dir = os.path.join(c.dir, g + '_rst')
        out[g + '_restart'] = restart_pair(sub, deck, 8, 4, dict(o, **mb))['maxdiff']
        u = os.path.join(b, 'mn.user.hst')
        out[g + '_dE'] = rel_drift(hst_col(u, 'Etot'))
        p, m = hst_col(u, 'Lz'), hst_col(u, 'M')
        out[g + '_dLz'] = float(np.abs(p - p[0]).max()/max(abs(p[0]), abs(m[0])))
        out[g + '_divb'] = divb_max(b)
        lg = [ln.split() for ln in open(os.path.join(b, 'mn.log')) if ln[0] != '#']
        out[g + '_fofc'] = sum(int(ln[7]) for ln in lg)
    return out


def t_mhd_wrap(c):
    """<mhd> on a theta-periodic spherical-polar wedge (the shared wrap face states, as
    the cubed-sphere seams): am_wb turning, its field threading the wrap, uct EMF, 16
    cycles.  One MeshBlock along x2 with <mhd>/wrap_check: the largest difference of the
    x2 fluxes (before the seam average) and of the wrap face's EMFs (before the edge
    exchange) between the wrap's two sides; dE, dM, dLz and div B; 2 x 2 MeshBlocks on 1
    vs 2 ranks and restart (8 + 8) bitwise.  The wedge pi/2 +- 0.25 has sin(x2min) !=
    sin(x2max) in floating point: the wrap's one area / edge length is the mirror grid's
    (ThetaFaceMirror), so its two B.n copies stay the same.  (No diffusion: the resistive
    fluxes are each side's own; no floor: M is conserved.)"""
    o = dict(MHD_SP, **{'mesh/x2min': np.pi/2 - 0.25, 'mesh/x2max': np.pi/2 + 0.25,
                        'mesh/ix2_bc': 'periodic', 'mesh/ox2_bc': 'periodic',
                        'mhd/fofc': 'false', 'mhd/emf_scheme': 'uct', 'mhd/dfloor': 1e-10,
                        'mhd/eta_ohm_const': 0.0, 'mhd/eta_ad': 0.0, 'time/nlim': 16})
    mb = {'meshblock/nx2': 8, 'meshblock/nx3': 8}
    deck = 'mhd_noise.athinput'
    a = c.run(deck, 'one', dict(o, **{'mhd/wrap_check': 'true'}))
    w = re.findall(r'MHD WRAPCHECK cycle \d+ (flux|emf) (\S+)',
                   open(os.path.join(a, 'run.log')).read())
    out = {'wrap_' + k: max([float(v) for q, v in w if q == k] or [-1.0])
           for k in ('flux', 'emf')}
    u = os.path.join(a, 'mn.user.hst')
    out['dE'] = rel_drift(hst_col(u, 'Etot'))
    out['dM'] = rel_drift(hst_col(u, 'M'))
    p, m = hst_col(u, 'Lz'), hst_col(u, 'M')
    out['dLz'] = float(np.abs(p - p[0]).max()/max(abs(p[0]), abs(m[0])))
    out['divb'] = divb_max(a)
    b = c.run(deck, 'mb22', dict(o, **mb))
    n, out['ranks'], _ = vett.compare_dirs(b, c.run(deck, 'mpi', dict(o, **mb), ranks=2))
    out['restart'] = restart_pair(c, deck, 16, 8, dict(o, **mb))['maxdiff']
    return out


TABLE_EOS = {'mhd/eos': 'general', 'mhd/general_eos': 'table', 'mhd/eos_h2': 'false',
             'mhd/eos_metal_ionization': 'false', 'mhd/eos_radiation': 'false',
             'mhd/eos_xh': 0.653848, 'mhd/eos_yhe': 0.326395, 'mhd/eos_a_metal': 16,
             'mhd/eos_logd_min': -21, 'mhd/eos_logd_max': -1, 'mhd/eos_logt_min': 2.9,
             'mhd/eos_logt_max': 6.8, 'mhd/eos_dlog': 0.02}


def mhd_budgets(c, cases, more=()):
    """the closed <mhd> + <rad_vet> problems of mhd_vet / mhd_geneos, cases = (deck, mesh,
    keys), 8 cycles: a second MeshBlock layout, 2 MPI ranks, restart (4 + 4 cycles), a
    forced dt_retry with factor 1 and div B; mass, energy (gas + magnetic + radiation) and
    L_z drifts.  Four runs each: a one MeshBlock (per panel), b the other layout, r as b on
    2 ranks with the retry in cycle 2 and a restart file after 4, and r's second half from
    that file.  b = r bit for bit: neither the ranks nor the retry change anything.  All
    but the second halves start at once, with the runs of more (specs of c.runs); returns
    (the numbers, more's run directories)"""
    def diff(x, y):
        return max(vett._bin_diff(p, q)[0] for p, q in vett.pairs(x, y))
    S = []
    for deck, g, over in cases:
        mb = dict(over, **{'meshblock/nx3': 8})
        if g == 'cs':
            mb['meshblock/nx2'] = 8
        retry = dict(mb, **{
            'time/dt_retry_force_cycle': 2, 'time/dt_retry_force_fac': 1.0,
            'output9/file_type': 'rst', 'output9/dcycle': 4})
        S += [(deck, g, over, {}), (deck, g + '_mb', mb, {}),
              (deck, g + '_mpi', retry, {'ranks': 2})]
    D = c.runs(list(more) + S)
    more, D = D[:len(more)], D[len(more):]
    # (the second file, of cycle 4, in a directory of its own: r keeps its dumps)
    for (_, g, _), r in zip(cases, D[2::3]):
        t = os.path.join(c.dir, g + '_rst', 'rst')
        os.makedirs(t)
        os.rename(vett.glob_rst(r)[1], os.path.join(t, 'half.rst'))
    T = c.runs([('', g + '_rst', {'time/nlim': 8}, {'restart': 'rst/half.rst', 'ranks': 2})
                for _, g, _ in cases])
    out = {'warnings': warn(*D)}
    for (_, g, _), a, b, r, t in zip(cases, D[::3], D[1::3], D[2::3], T):
        same = diff(vett.bins(b), vett.bins(r))
        if 'reason=forced' not in open(os.path.join(r, 'run.log')).read():
            same = np.inf   # (no step was tried again)
        out.update({g + '_layout': diff(vett.bins(a), vett.bins(b)), g + '_ranks': same,
                    g + '_retry': same, g + '_divb': divb_max(a),
                    g + '_restart': vett.compare_dirs(r, t, last_only=True)[1]})
        base = {'ct': 'rw'}.get(g, g)
        out[g + '_dM'] = rel_drift(hst_col(os.path.join(a, base + '.mhd.hst'), 'mass'))
        if g == 'ct':
            er = np.array([vett.read_bin(q)['vet_e'].mean() for q in vett.bins(a, 'vet')])
            e = er + np.array([vett.read_bin(p)['ener'].mean()
                               for p in vett.bins(a, 'mhd_u_bcc')])
        else:
            u = os.path.join(a, base + '.user.hst')
            er = hst_col(u, 'Er')
            e = hst_col(u, 'Eg') + er
            lz = hst_col(u, 'Lz_tot')[1:]
            out[g + '_dLz'] = float(np.abs(lz - lz[0]).max() /
                                    np.abs(hst_col(u, 'Lgz')).max())
        out[g + '_dE'], out[g + '_moved'] = rel_drift(e), rel_drift(er)
    return out, more


def mhd_cases(c, over):
    return mhd_budgets(c, [(deck, g, over.get(g, {})) for g, deck in (
        ('cs', 'mhd_shell_cs.athinput'), ('sp', 'mhd_shell_sp.athinput'),
        ('ct', 'mhd_box.athinput'))])[0]


def t_mhd_vet(c):
    """<mhd> + <rad_vet> with Ohmic and ambipolar diffusion and FOFC, 8 cycles: closed
    shells on the cubed sphere and spherical polar, a periodic Cartesian box.  Energy (gas
    + magnetic + radiation; moved: the radiation's change), mass and L_z drifts, div B; a
    second MeshBlock layout, 2 MPI ranks, restart (4 + 4 cycles) and a forced dt_retry
    with factor 1."""
    return mhd_cases(c, {})


def t_mhd_rkg(c):
    """mhd_vet with the Ohmic and ambipolar terms by the Strang RKG super-steps
    (use_rkg_sts, rkg_strang; around the radiation stages): the same budgets, layout,
    ranks, restart and forced dt_retry."""
    k = {'mhd/use_rkg_sts': 'true', 'mhd/rkg_strang': 'true'}
    return mhd_cases(c, dict.fromkeys(('cs', 'sp', 'ct'), k))


def t_mhd_geneos(c):
    """mhd_vet with eos = general and the ionizing table (general_eos = table, the
    composition of star3d_cs; built at start-up), with absorption: the gas and the
    radiation exchange energy through the table."""
    u = {'units/length_cgs': 1e11, 'units/mass_cgs': 1e27, 'units/time_cgs': 1e5}
    sh = dict(TABLE_EOS, **{'units/length_cgs': 1e11, 'units/mass_cgs': 1e25,
                            'units/time_cgs': 1.1e3, 'rad_vet/kappa_p': 1e-4,
                            'rad_vet/kappa_e': 1e-4})
    return mhd_cases(c, {'cs': sh, 'sp': sh, 'ct': dict(TABLE_EOS, **u)})


MHDWAVE = (  # mode, P_rad/P_gas, x (as RADWAVE), direction, cells, other keys
    ('fast', 0.01, 1.0, 'x1', (32, 64)), ('slow', 0.01, 1.0, 'x1', (32, 64)),
    ('fast', 1.0, 100.0, 'x1', (32, 64)), ('slow', 1.0, 100.0, 'x1', (32, 64)),
    ('fast', 100.0, 0.1, 'x1', (32, 64)), ('slow', 100.0, 0.1, 'x1', (32, 64)),
    ('fast', 10.0, 0.01, 'x1', (32, 64)), ('slow', 10.0, 0.01, 'x1', (32, 64)),
    ('alfven', 1.0, 1.0, 'x1', (32, 64)), ('fast', 1.0, 100.0, 'xy', (16, 32)),
    ('slow', 1.0, 100.0, 'xy', (16, 32)), ('alfven', 1.0, 1.0, 'xy', (16, 32)),
    ('fast', 1.0, 100.0, 'xyz', (16, 32)), ('slow', 1.0, 100.0, 'xyz', (16, 32)))


def mhd_wave_keys(mode, prat, x, di, n, eta=0.0, ead=0.0):
    """the keys of one radiation-MHD wave over one period, its frequency, left
    eigenvector, k unit vector and the two transverse unit vectors"""
    cl, amp = 1.0e3, 1.0e-3
    kap = x*cl*64/vett.radmhd_root(prat, 1.0, cl, 'alfven')[3]
    w, ar, eig, b0, left = vett.radmhd_root(prat, kap, cl, mode, eta=eta, ead=ead)
    m, L, kv = {'x1': ((n, 4, 1), (1.0, 4.0/n, 1.0), (1.0, 0.0, 0.0)),
                'xy': ((n, 2*n, 1), (0.5*5**0.5, 5**0.5, 1.0), (2/5**0.5, 1/5**0.5, 0.0)),
                'xyz': ((n, n, n), (3**0.5,)*3, (3**-0.5,)*3)}[di]
    kv = np.array(kv)
    t = np.array([-kv[1], kv[0], 0.0])/np.hypot(kv[0], kv[1])
    s, B = np.cross(kv, t), b0*(kv + t)*0.5**0.5
    tl = 2.0*np.pi/w.real
    o = {'time/tlim': tl, 'rad_vet/c_light': cl, 'rad_vet/arad': ar,
         'rad_vet/implicit_cfl': -1.0, 'problem/radwave_amp': amp,
         'problem/radwave_dir': di, 'output1/dt': tl/16, 'output2/dt': tl/16}
    for q in range(3):
        o.update({'mesh/nx%d' % (q+1): m[q], 'meshblock/nx%d' % (q+1): m[q],
                  'mesh/x%dmax' % (q+1): L[q], 'problem/vet_b0_%d' % (q+1): B[q]})
    if di != 'x1':
        o['mesh/layout_tile'] = 8
    if eta > 0.0:
        o.update({'mhd/ohmic_resistivity': 'constant', 'mhd/eta_ohm_const': eta})
    if ead > 0.0:
        o.update({'mhd/ambipolar': 'constant', 'mhd/eta_ad': ead})
    o.update({'rad_vet/kappa_' + q: kap for q in 'pef'})
    o.update({'problem/' + q: v for q, v in eig.items()})
    return o, w, left, kv, t, s


def mhd_wave(d, mode, w, left, kv, t, s):
    """one radiation-MHD wave of mhd_wave_keys, run d, one period: (d c_ph/c_ph, d damping
    / omega, exact damping per radian, warnings); the mode's amplitude = the left
    eigenvector . the k Fourier amplitudes of the dumps."""
    amp = 1.0e-3
    ts, a = [], []
    xs = vett.cell_centres(d)
    ph = 2.0*np.pi*(kv[0]*xs[0][None, None, :] + kv[1]*xs[1][None, :, None] +
                    kv[2]*xs[2][:, None, None])
    for f, g in vett.pairs(vett.bins(d, 'mhd_w_bcc'), vett.bins(d, 'vet')):
        u, r = vett.read_bin(f), vett.read_bin(g)

        def dot(names, q):
            return sum(u[nm]*q[i] for i, nm in enumerate(names))
        vel, bcc = ('velx', 'vely', 'velz'), ('bcc1', 'bcc2', 'bcc3')
        if mode == 'alfven':
            y = [dot(vel, s), dot(bcc, s)]
        else:
            y = [u['dens'], dot(vel, kv), dot(vel, t), dot(bcc, t),
                 2.0/3.0*u['eint']/u['dens'], r['vet_e']]
            y.append(sum(r['vet_f%d' % (i+1)]*kv[i] for i in range(3)) - 4/3*y[5]*y[1])
        a.append(left @ np.array([2.0*np.mean(z*np.exp(-1j*ph))/amp for z in y]))
        ts.append(u['time'])
    ts, a = np.array(ts), np.array(a)
    wm = complex(-np.polyfit(ts, np.unwrap(np.angle(a)), 1)[0],
                 np.polyfit(ts, np.log(np.abs(a)), 1)[0])
    return (float(wm.real/w.real - 1.0), float((wm.imag - w.imag)/w.real),
            float(-w.imag/w.real), warn(d))


def t_order_mhd(c):
    """the fast magnetosonic wave of mhd_radwave_sc (P_rad/P_gas 1, along x1, 32 cells, one
    period), time step T/128 ... T/512: x = 1e-6 (exchange stiffness z = dt
    (c kappa + 4 c kappa a T^3/(rho c_v)) 1.4 ... 0.36), x = 100 (stiff, z ~ 1e8) and x =
    1 (z ~ 1e6) with Ohmic and ambipolar diffusion (explicit in the stages; _rkg: by the
    Strang RKG super-steps around the step); successive
    orders of E, v_x and the transverse field (the budget's default tolerances: the thin
    wave's E error is at the solve tolerance, reported)."""
    out, runs = {}, []
    waves = (('', 1.0e-6, 0.0, 0.0), ('_stiff', 100.0, 0.0, 0.0),
             ('_ni', 1.0, 0.02, 0.005), ('_rkg', 1.0, 0.02, 0.005))
    for tag, x, eta, ead in waves:
        o = mhd_wave_keys('fast', 1.0, x, 'x1', 32, eta, ead)[0]
        tl = o['time/tlim']
        o.update({'time/cfl_number': 10.0, 'output1/dt': tl, 'output2/dt': tl})
        if tag == '_rkg':   # (the Strang RKG super-steps wrap the step)
            o.update({'mhd/use_rkg_sts': 'true', 'mhd/rkg_strang': 'true'})
        runs += [('mhd_wave.athinput', 'T%d%s' % (m, tag), dict(o, **{
            'time/dt_fixed': tl/m}), {}) for m in (128, 256, 512)]
    dirs = c.runs(runs)
    for i, (tag, _, _, _) in enumerate(waves):
        S = {'E': [], 'v': [], 'B': []}
        for d in dirs[3*i:3*i+3]:
            u = vett.last_bin(d, 'mhd_w_bcc')
            S['E'].append(vett.last_bin(d, 'vet')['vet_e'])
            S['v'].append(u['velx'])
            S['B'].append(u['bcc2'])
        for k, v in S.items():
            out['err_' + k + tag], out['order_' + k + tag] = succ_orders(v)
    return out


def joule_decks():
    """a strong field that decays by Ohmic and ambipolar diffusion in gas that absorbs
    (optical depth about 1): a helix (0, cos kx, sin kx) in a periodic Cartesian box, an
    azimuthal field in closed shells: {mesh: (deck, keys)}"""
    ni = {'mhd/ohmic_resistivity': 'constant', 'mhd/eta_ohm_const': 0.05,
          'mhd/ambipolar': 'constant', 'mhd/eta_ad': 0.02, 'mhd/use_rkg_sts': 'true',
          'mhd/fofc': 'false', 'time/cfl_number': 10.0, 'time/nlim': -1,
          'rad_vet/implicit_cfl': -1.0, 'rad_vet/ray_lc_old': 0,
          'output2/variable': 'mhd_u_bcc'}
    ct = dict(ni, **{'problem/radwave_eig_%s_%s' % (q, r): 0.0
                     for q in 'vtef' for r in ('re', 'im')})
    ct.update({'mesh/nx1': 32, 'meshblock/nx1': 32, 'mesh/x2max': 0.125,
               'rad_vet/arad': 3.0, 'rad_vet/c_light': 10.0, 'problem/radwave_amp': 1.0,
               'problem/radwave_eig_d': 0.0, 'problem/radwave_eig_bt_re': 1.5,
               'problem/radwave_eig_bs_im': -1.5, 'mhd/reconstruct': 'dc'})
    ct.update({'rad_vet/kappa_' + q: 1.0 for q in 'pef'})
    sh = dict(ni, **{'mesh/nx1': 16, 'meshblock/nx1': 16, 'mesh/x1max': 2.0,
                     'rad_vet/kappa_s': 0.0, 'problem/gas_rho': 1.0,
                     'problem/gas_temp': 1.0, 'problem/e_out': 1.0,
                     'problem/r0': 1.5, 'problem/width': 0.2, 'problem/b_azi': 1.0,
                     'output3/dt': 1.0e30})
    sh.update({'%s/nx%d' % (b, q): 8 for b in ('mesh', 'meshblock') for q in (2, 3)})
    sh.update({'rad_vet/kappa_' + q: 2.0 for q in 'pef'})
    return {'ct': ('mhd_wave.athinput', ct),
            'sp': ('mhd_shell_sp.athinput', dict(sh, **{'problem/gas_rot': 0.0,
                                                        'problem/gas_vth': 0.0})),
            'cs': ('mhd_shell_cs.athinput', dict(sh, **{'problem/gas_rot': 0.0,
                                                        'problem/gas_vr': 0.0}))}


def joule_exact(t, n=2000):
    """(E, |B|) of joule_decks' box at time t.  The helix is force free and |B| and |J|
    are uniform: the gas stays at rest (on the grid without reconstruction: a limiter
    clips each component at its own maximum), ambipolar diffusion does nothing, B decays
    as exp(-eta k^2 t), and gas and light follow de/dt = eta k^2 B^2 - X, dE/dt = X = c
    kappa (a T^4 - E), e = 3/2 T (n steps RK4).  The grid's own k = 2 sin(k dx/2)/dx, and
    its field is the difference of the potential 1.5/k over a cell"""
    kg = 64.0*np.sin(np.pi/32.0)
    ek, b0 = 0.05*kg**2, 1.5*kg/(2.0*np.pi)

    def rhs(x, y):
        ex = 10.0*(3.0*(y[0]/1.5)**4 - y[1])
        return np.array([ek*(b0*np.exp(-ek*x))**2 - ex, ex])
    y, h = np.array([1.5, 3.0]), t/n
    for i in range(n):
        a = rhs(i*h, y)
        b = rhs((i + 0.5)*h, y + 0.5*h*a)
        c = rhs((i + 0.5)*h, y + 0.5*h*b)
        y = y + h/6.0*(a + 2.0*b + 2.0*c + rhs((i + 1)*h, y + h*c))
    return y[1], b0*np.exp(-ek*t)


def t_mhd_joule(c):
    """the heat of Ohmic and ambipolar diffusion becomes light, with the diffusion in
    Strang RKG super-steps (joule_decks, steady light), on the three meshes, time step
    T/16, T/32, T/64: errors and orders of E and |B| against an answer that does not come
    from the super-steps: the box: joule_exact; the shells, to T/2 at the same steps:
    the same shell with the diffusion in the step's own stages, at T/256.  Where the
    closing half's heat is in no solve of the step E is first order.  end: the error at
    T/64.  dE: the drift of gas + magnetic + radiation energy; lit: the light's energy
    more than in the same run without diffusion; rest: the box's largest speed"""
    out, n = {'warnings': 0}, (16, 32, 64)
    off = {'mhd/' + q: None for q in ('ohmic_resistivity', 'eta_ohm_const', 'ambipolar',
                                      'eta_ad', 'use_rkg_sts')}
    runs = [('T%d' % m, m, {}) for m in n] + [('off', 16, off)]
    runs = {g: runs + ([] if g == 'ct' else [('ref', 256, {'mhd/use_rkg_sts': None})])
            for g in ('ct', 'sp', 'cs')}
    dirs = iter(c.runs([(deck, g + '_' + t, dict(o, **dict(k, **{
        'time/dt_fixed': 0.1/m, 'time/tlim': 0.1 if g == 'ct' else 0.05})), {})
                        for g, (deck, o) in joule_decks().items()
                        for t, m, k in runs[g]]))
    for g in joule_decks():
        S = {}
        for tag, _, _ in runs[g]:
            d = next(dirs)
            u, r = vett.last_bin(d, 'mhd_u_bcc'), vett.last_bin(d, 'vet')
            S[tag] = [r['vet_e'], np.sqrt(sum(u['bcc%d' % q]**2 for q in (1, 2, 3)))]
            out['warnings'] += warn(d)
            if g == 'ct':
                ev = [(vett.read_bin(p)['ener'].mean(), vett.read_bin(q)['vet_e'].mean())
                      for p, q in vett.pairs(vett.bins(d, 'mhd_u_bcc'),
                                             vett.bins(d, 'vet'))]
                eg, er = np.array(ev).T
            else:
                h = os.path.join(d, g + '.user.hst')
                eg, er = hst_col(h, 'Eg'), hst_col(h, 'Er')
            if tag == 'T64':
                erl, out[g + '_dE'] = er[-1], rel_drift(eg + er)
                if g == 'ct':
                    out['ct_rest'] = float(max(np.abs(u['mom%d' % q]/u['dens']).max()
                                               for q in (1, 2, 3)))
            elif tag == 'off':
                out[g + '_lit'] = float(erl/er[-1] - 1.0)
        ref = S['ref'] if g != 'ct' else joule_exact(0.1)
        for q, v in enumerate(('E', 'B')):
            e = [float(np.abs(S['T%d' % m][q] - ref[q]).sum()/np.abs(
                 ref[q]*np.ones_like(S['T64'][q])).sum()) for m in n]
            out['%s_err_%s' % (g, v)], out['%s_end_%s' % (g, v)] = e, e[-1]
            out['%s_order_%s' % (g, v)] = [float(np.log2(e[i]/e[i+1])) for i in (0, 1)]
    return out


MHDWAVE_SC = (('fast', 1.0, 100.0), ('alfven', 1.0, 1.0), ('fast', 10.0, 0.01),
              ('slow', 10.0, 0.01))


def t_mhd_radwave_sc(c):
    """mhd_radwave's waves along x1 with the RAY closure (closure_form = extrap1, the
    short-characteristics Eddington tensor) in place of D = I/3: a trapped fast wave
    (P_rad/P_gas 1, x = 100), an Alfven wave (x = 1) and fast and slow waves in thin-ish
    gas (P_rad/P_gas 10, x = 0.01), 64 cells, one period (the slow wave half of one, 9
    dumps: both errors are of rates), against the eigenmode of the Eddington moment
    system (vett.radmhd_root): phase speed and damping errors."""
    out = {'err_cph': [], 'err_damp': [], 'warnings': 0}
    keys = [mhd_wave_keys(mode, p, x, 'x1', 64) for mode, p, x in MHDWAVE_SC]
    for q, k in zip(MHDWAVE_SC, keys):
        if q[0] == 'slow':   # (6 times the fast wave's steps a period)
            k[0]['time/tlim'] *= 0.5
    dirs = c.runs([('mhd_wave.athinput', 'sc%d_%s' % (i, q[0]), k[0], {})
                   for i, (q, k) in enumerate(zip(MHDWAVE_SC, keys))])
    for d, q, k in zip(dirs, MHDWAVE_SC, keys):
        cph, damp, _, w = mhd_wave(d, q[0], *k[1:])
        out['err_cph'].append(abs(cph))
        out['err_damp'].append(abs(damp))
        out['warnings'] += w
    return out


def t_rot_restart(c):
    """the rotating cubed-sphere shell of layout_cs, 1 rank: 8 cycles straight vs 4 + a
    restart to 8 (maxdiff_restart: the lines' light carried by the file) and a forced
    dt_retry of cycle 4 with factor 1 (maxdiff_retry: the retried step starts from the
    same light), bitwise."""
    o = {'time/nlim': 8, 'mesh/nghost': 3, 'mesh/nx2': 16, 'mesh/nx3': 16,
         'meshblock/nx2': 16, 'meshblock/nx3': 16, 'rad_vet/kappa_p': 0.1,
         'rad_vet/kappa_e': 0.1, 'rad_vet/kappa_s': 0.5, 'time/dt_fixed': 0.01}
    out = {'maxdiff_restart': restart_pair(c, 'shell_cs.athinput', 8, 4, o)['maxdiff']}
    r = dict(o, **{'time/dt_retry': 'true'})
    a = c.run('shell_cs.athinput', 'retry0', r)
    b = c.run('shell_cs.athinput', 'retry1', dict(r, **{'time/dt_retry_force_cycle': 4,
                                                        'time/dt_retry_force_fac': 1.0}))
    out['maxdiff_retry'] = max(vett._bin_diff(x, y)[0]
                               for x, y in vett.pairs(vett.bins(a), vett.bins(b)))
    out['retried'] = int('reason=forced' in open(os.path.join(b, 'run.log')).read())
    out['warnings'] = warn(a)   # (b's one warning: the forced retry itself)
    return out


# ---------------------------------------------------------------------------------------
# well-balancing: a radiative hydrostatic envelope stays at rest

# lvl: wellbalance_dynamic with force_reference = wb_level (x1-shell bins), four
# MeshBlocks along x1, sp with mirror theta walls (a vacuum wall leaks radiation: no
# equilibrium)
WB_LVL = {'hydro/wellbalance_static': 'false',
          'hydro/wellbalance_static_reconst': 'false',
          'hydro/wellbalance_dynamic': 'true', 'hydro/wb_x1': 'true',
          'hydro/wb_dirs': 'all', 'hydro/wb_option': 'isothermal',
          'rad_vet/force_reference': 'wb_level',
          'rad_vet/implicit_bc_x1min': 'flux', 'rad_vet/implicit_flux_x1min': 0.024,
          'mesh/nghost': 3, 'mesh/layout_tile': None, 'mesh/layout_tile_x1': 12,
          'meshblock/nx1': 12, 'output2/file_type': 'bin', 'output2/bin_double': 'true',
          'output2/dt': 1e30, 'output2/variable': 'hydro_w'}


def t_wb(c, deck, lvl, tlim, top=None):
    """max v / c_s of the envelope; lvl:
    wb_level's envelope (WB_LVL) to tlim on 4 ranks (top: that run's own keys), and 6
    cycles: 1 vs 4 ranks, a restart from the 4 ranks' file of cycle 3 and a forced dt_retry
    at cycle 3 against straight (maxdiff, bitwise)"""
    out = {}
    d = c.run(deck, 'run')
    v = hst_col(os.path.join(d, 'rh.user.hst'), 'vcs_max')
    out['vmax_over_cs'] = float(v.max())
    o = dict(WB_LVL, **lvl)
    d = c.run(deck, 'lvl', dict(o, **dict(top or {}, **{'time/tlim': tlim})), ranks=4)
    out['lvl_vmax_over_cs'] = float(hst_col(os.path.join(d, 'rh.user.hst'),
                                            'vcs_max').max())
    o.update({'time/nlim': 6, 'time/dt_retry': 'true', 'output1/dcycle': 1})
    a = c.run(deck, 'lvl_r4', dict(o, **{'output9/file_type': 'rst', 'output9/dcycle': 3}),
              ranks=4)
    out['lvl_ranks_maxdiff'] = vett.compare_dirs(c.run(deck, 'lvl_r1', o), a)[1]
    out['lvl_retry_maxdiff'] = vett.compare_dirs(a, c.run(deck, 'lvl_retry', dict(o, **{
        'time/dt_retry_force_cycle': 3, 'time/dt_retry_force_fac': 1.0}), ranks=4))[1]
    b = c.run('', 'restarted', {'output9/dcycle': 1000}, ranks=4,
              restart=os.path.abspath(vett.glob_rst(a)[1]))   # (start, middle, end)
    out['lvl_restart_maxdiff'] = vett.compare_dirs(a, b, last_only=True)[1]
    out['warnings'] = warn(*[os.path.join(c.dir, t) for t in
                             ('lvl', 'lvl_r1', 'lvl_r4', 'lvl_retry', 'restarted')])
    return out


def t_wb_sp(c):
    return t_wb(c, 'rhse_sp.athinput', {
        'mesh/nx2': 8, 'meshblock/nx2': 8}, 1.0)


def t_wb_ext(c):
    """gas at rest over a potential with a bottom and a top, where p has extrema: max
    v/c_s at 96 (and 192) cells.  iso: T constant, the background is exact (closed walls;
    dE: the relative drift of the total energy).  poly: a T gradient, exact ghosts (a
    closed wall has its own first-order error), second order.  lin: T goes on changing
    where the potential turns, both turns on a cell face, so a half cell there spans
    almost no potential (a star whose light force crosses gravity): second order too; a
    walk whose density runs off there moves the gas at 0.2 c_s.  off: no hydrostatic
    background at all, must move (0.15 c_s); keep: wb_ext_keep = true for wb_ext_ref, at
    rest.  sense: a bump of the gas,
    p highest where the background's p is lowest, 4 cycles: the key must change nothing
    (maxdiff)"""
    def vmax(d):
        log = open(os.path.join(d, 'run.log')).read()
        return float(re.search(r'max.dv./cs (\S+)', log).group(1))
    poly = {'problem/strat': 'polytropic', 'mesh/ix1_bc': 'user', 'mesh/ox1_bc': 'user'}
    a, b = 2.0**0.25, 2.0**(78.0/96.0)   # (faces 24 and 78 of 96)
    lin = dict(poly, **{'problem/strat': 'linrho', 'problem/beta': 0.25,
                        'problem/gm': 0.3, 'problem/x0': 0.5*(a + b),
                        'problem/r_ref': 0.5*(a + b), 'problem/soft': (b - a)/np.pi})
    none = {'hydro/wellbalance_dynamic': 'false', 'hydro/wb_x1': 'false'}
    off = {'hydro/wb_ext_ref': 'false', 'hydro/wb_ext_keep': 'false'}
    keep = {'hydro/wb_ext_ref': 'false', 'hydro/wb_ext_keep': 'true'}
    fine = {'mesh/nx1': 192, 'meshblock/nx1': 96}
    bump = {'mesh/x1min': 1.6, 'mesh/f_stretch_r': -np.log(1.25), 'mesh/ix1_bc': 'user',
            'mesh/ox1_bc': 'user', 'problem/flow': 'pulse', 'problem/bump': 0.1,
            'problem/s0': 1.755, 'problem/delta': 0.05, 'time/nlim': 4}
    d = c.runs([('wb_ripple.athinput', t, o, {}) for t, o in (
        ('iso', {}), ('off', none), ('poly', poly), ('poly2', dict(poly, **fine)),
        ('bump', bump), ('bump_off', dict(bump, **off)),
        ('lin', lin), ('lin2', dict(lin, **fine)), ('keep', keep))])
    v = [vmax(x) for x in d[:4] + d[6:]]
    e = hst_col(os.path.join(d[0], 'rip.hydro.hst'), 'tot-E')
    return {'iso': v[0], 'off': v[1], 'keep': v[6], 'poly': v[2], 'poly2': v[3],
            'order': float(np.log2(v[2]/v[3])), 'lin': v[4], 'lin2': v[5],
            'order_lin': float(np.log2(v[4]/v[5])),
            'dE': float(np.abs(e/e[0] - 1.0).max()),
            'sense_maxdiff': vett.compare_dirs(d[4], d[5])[1]}


def t_wb_cs(c):
    # (lvl at 16 cells per panel edge: the overlap foot reads a footprint average, which
    # differs from a point value at O(h^2) by the cells' second moments, largest at the
    # cube corners; at 8 that alone exceeds the bound)
    n16 = {'mesh/nx2': 16, 'mesh/nx3': 16, 'meshblock/nx2': 16, 'meshblock/nx3': 16}
    return t_wb(c, 'rhse_cs.athinput', {}, 0.5, n16)


def t_mhd_wb(c):
    """wb_sp / wb_cs under <mhd>: max v / c_s of the envelope at rest on sp, cs and
    Cartesian, static WB without a field, with a force-free one (field: the monopole 1e-3
    on sp and cs, an oblique uniform field on Cartesian) and with eos = general (geneos,
    not cs), to t = 1.25, half a sound crossing (to 2.5 the largest speed grows by at most a
    quarter); restart: sp with the field, 10 + 10 cycles.  dyn: Cartesian with
    wellbalance_dynamic (wb_dirs = all, wb_level), without a field, with the field and
    with eos = general. monopole: the field 0.1 on sp, whose J x B truncation the static
    background does not hold (second order)."""
    ge = {'mhd/eos': 'general', 'units/length_cgs': 1.0, 'units/mass_cgs': 1.0,
          'units/time_cgs': 1.0}
    dyn = {'mhd/wellbalance_static': 'false', 'mhd/wellbalance_static_reconst': 'false',
           'mhd/wellbalance_dynamic': 'true', 'mhd/wb_x1': 'true', 'mhd/wb_dirs': 'all',
           'mhd/wb_option': 'isothermal', 'rad_vet/force_reference': 'wb_level',
           'rad_vet/implicit_bc_x1min': 'flux', 'rad_vet/implicit_flux_x1min': 0.024}
    mono = {'problem/rh_b1': 1e-3}
    unif = {'problem/rh_b%d' % q: 0.02 for q in (1, 2, 3)}
    pair = dict(mono, **{
        'output2/file_type': 'bin', 'output2/bin_double': 'true', 'output2/dt': 1e30,
        'output2/variable': 'mhd_w_bcc'})
    runs = [(k, g, '_' + k if k != 'static' else '', o) for g, fld in (
        ('sp', mono), ('cs', mono), ('ct', unif)) for k, o in (
            ('static', {}), ('field', fld), ('geneos', ge)) if (g, k) != ('cs', 'geneos')]
    runs += [('dyn', 'ct', tag, dict(dyn, **o)) for tag, o in (
        ('_dyn', {}), ('_dyn_field', unif), ('_dyn_geneos', ge))]
    runs.append(('monopole', 'sp', '_mono', {'problem/rh_b1': 0.1}))
    *d, straight = c.runs([('mhd_rhse_%s.athinput' % g, g + tag, dict(o, **{
        'time/tlim': 1.25}), {}) for _, g, tag, o in runs] + [
            ('mhd_rhse_sp.athinput', 'straight', straight_keys(pair, 20, 10), {})])
    out = {'static': [], 'field': [], 'geneos': [], 'dyn': [], 'monopole': [],
           'warnings': warn(*d)}
    for (k, _, _, _), x in zip(runs, d):
        out[k].append(float(hst_col(os.path.join(x, 'rh.user.hst'), 'vcs_max').max()))
    return dict(out, monopole=out['monopole'][0], restart_maxdiff=restart_pair(
        c, 'mhd_rhse_sp.athinput', 20, 10, pair, straight=straight)['maxdiff'])


def t_shell_force_cs(c):
    """the cubed-sphere shell at rest, spherically symmetric and opaque, 8 cycles: the gas
    is pushed along r alone.  lat: rms lateral over rms radial velocity; rad: rms of the
    radial velocity about its shell mean over rms radial velocity.  (wb_cs cannot see
    such a force: its force_reference withholds all of the static state's.)"""
    d = c.run('shell_cs.athinput', 'run', {
        'problem/lat_amp': 0, 'problem/rho_lat_amp': 0, 'problem/gas_rot': 0,
        'problem/gas_vr': 0, 'rad_vet/kappa_s': 300, 'time/nlim': 8,
        'output2/variable': 'hydro_w'})
    b = [x for _, x in vett.read_blocks(vett.bins(d, 'hydro_w')[-1])]
    v = [np.array([x[n] for x in b]) for n in ('velx', 'vely', 'velz')]   # (m, k, j, i)
    rms = np.sqrt((v[0]**2).mean())
    dv = v[0] - v[0].mean(axis=(0, 1, 2))
    return dict(lat=float(np.sqrt((v[1]**2 + v[2]**2).mean())/rms),
                rad=float(np.sqrt((dv**2).mean())/rms))


def t_seam_flux_cs(c):
    """gas at rest that only glows, 1 deep, E = 1 + 0.3 P_3 about a vertex, on the cubed
    sphere: the tangential flux F of the cells (the rows) against the lines' own (vet_vsc),
    rms over rms.  seam: the cells at a panel's edge, inside: those at least n/4 from it,
    ratio: seam/inside.  (Without the lateral stress in a seam face's flux law 0.136 and
    2.0: there the stress varies along the seam and along r as anywhere.)"""
    d = c.run('shell_cs.athinput', 'run', {
        'mesh/x1max': 2, 'mesh/nx1': 8, 'meshblock/nx1': 8, 'mesh/nx2': 16,
        'mesh/nx3': 16, 'meshblock/nx2': 16, 'meshblock/nx3': 16,
        'mesh/ox1_bc': 'outflow', 'rad_vet/implicit_bc_x1max': 'marshak',
        'rad_vet/implicit_ebath_x1max': 1e-3, 'time/evolution': 'kinematic',
        'hydro/rsolver': 'advect', 'problem/gas_rot': 0, 'problem/gas_vr': 0,
        'problem/rho_lat_amp': 0, 'problem/gas_rho': 1e6, 'problem/gas_teq': 'true',
        'problem/e_amp': 0, 'problem/lat_amp': 0.3, 'problem/lat_l': 3,
        'problem/user_hist': 'false', 'problem/am_hist': 'false', 'rad_vet/kappa_s': 0,
        'rad_vet/kappa_p': 1e-6, 'rad_vet/kappa_e': 1e-6, 'rad_vet/kappa_f': 1e-6,
        'output2/variable': 'vet_vsc'})
    f, g = [np.array([[z[v + b] for b in '23'] for _, z in
                      vett.read_blocks(vett.bins(d, u)[-1])])
            for u, v in (('vet', 'vet_f'), ('vet_vsc', 'vet_vh'))]   # (m, 2, k, j, i)
    n, e = f.shape[-2], ((f - g*C_CS)**2).sum(1)
    k = np.minimum(np.arange(n), n - 1 - np.arange(n))
    q = np.minimum(k[:, None], k)
    out = {t: float(np.sqrt(e[:, m].mean()/((g*C_CS)**2).sum(1).mean()))
           for t, m in (('seam', q == 0), ('inside', q >= n//4))}
    return dict(out, ratio=out['seam']/out['inside'], warnings=warn(d))


def t_bath_uniform(c):
    """a uniform field in equilibrium with the baths of both x1 ends stays uniform, sp and
    cubed sphere with a fixed ray set: max |E - 1| over every cycle's dump (the moment
    solve's incoming flux is the ray set's own half-range sum, ScHalfSum); sp: a band
    without clamped reads near the poles (vet_gd_band_colat 5: a clamped read stops)."""
    cs = {'mesh/use_spherical_polar': 'false', 'mesh/use_polar_boundary': 'false',
          'mesh/use_cubed_sphere': 'true', 'mesh/nx3': 16}
    for x in ('x2', 'x3'):
        cs.update({'mesh/%smin' % x: -1.0, 'mesh/%smax' % x: 1.0,
                   'mesh/i%s_bc' % x: 'panel', 'mesh/o%s_bc' % x: 'panel'})
    out = {}
    for g, o in (('sp', {}), ('cs', cs)):
        fs = vett.bins(c.run('bath_uniform.athinput', g, o), 'vet')
        e = [max(float(np.abs(x['vet_e'] - 1.0).max()) for _, x in vett.read_blocks(f))
             for f in fs]
        out['de_' + g], out['dumps_' + g] = max(e), len(e)
    return out


# the overlap foot on a wedge
FOOT = {'mesh/nx2': 32, 'mesh/nx3': 32, 'mesh/ix2_bc': 'periodic',
        'mesh/ox2_bc': 'periodic', 'meshblock/nx2': 32, 'meshblock/nx3': 32,
        'mesh/x2min': 0.5*np.pi - 0.8, 'mesh/x2max': 0.5*np.pi + 0.8, 'mesh/x3max': 2.0,
        'mesh/layout_invariant_mode': 'tile', 'mesh/layout_tile': 8,
        'mesh/use_grid_stretch_r': 'true',
        'rad_vet/verbose': 2}
# tests of a ray cut that moves.  An open inner end takes the lines down to it at once (its
# half range needs them), so there the cut has nowhere to move: no light through it (SHUT),
# or light poured in from the first step on, which draws the cut down to it (POUR)
SHUT = geotests.SHUT
POUR = dict(SHUT, **{'rad_vet/implicit_flux_x1min': 1.0})


def t_open_end_sp(c):
    """the light at open x1 faces in cells 1.5 to 2.4 deep: a scattering shell at E = 3 drains
    into baths E = 1 at both ends, 200 cycles.  The end cells' E and cell flux (what pushes the
    gas) against exact 1-D light (make_open_end_ref.py: 321 radii, 1500 steps, extrapolated in
    the step), relative.  Long characteristics"""
    r = c.run('bath_uniform.athinput', 'run', dict(FOOT, **{
        'mesh/use_polar_boundary': 'false', 'mesh/nx1': 32, 'mesh/f_stretch_r': -np.log(5/3),
        'meshblock/nx1': 32, 'rad_vet/kappa_s': 0.3, 'rad_vet/ray_cut_r': 0.003,
        'rad_vet/implicit_cfl': 30, 'problem/e_out': 3.0, 'time/nlim': 200,
        'output1/dcycle': 200, 'rad_vet/ray_lc': 'true'}))
    x = vett.read_bin(vett.bins(r, 'vet')[-1])
    e, f = (x[q].mean((0, 1)) for q in ('vet_e', 'vet_f1'))
    return {'cycle': int(x['cycle']), 'time': float(x['time']),
            'dE_end': max(abs(e[0]/1.1389 - 1), abs(e[-1]/1.1257 - 1)),
            'dF_end': max(abs(f[0]/-0.3249 - 1), abs(f[-1]/0.2263 - 1))}


def moving_slab(n=32):
    """a flat scattering slab with gas at v/c = .005 along x1: the overrides common to all
    grids, and those of a spherical-polar wedge, the cubed sphere (both r = 1000, height .5)
    and a box"""
    w = 5.0e-4
    o = {'mesh/nx1': n, 'meshblock/nx1': n, 'mesh/x1min': 1000.0, 'mesh/x1max': 1000.5,
         'mesh/use_polar_boundary': 'false', 'rad_vet/kappa_s': 2.0e-6,
         'rad_vet/implicit_cfl': 40.0, 'rad_vet/implicit_ebath_x1max': 1.0e-9,
         'rad_vet/gas_feedback': 'true', 'time/evolution': 'kinematic',
         'time/kinematic_momentum': 'velocity', 'hydro/rsolver': 'advect',
         'problem/gas_rho': 4.0e6, 'problem/gas_temp': 0.5, 'problem/gas_teq': None,
         'problem/e_out': 0.3, 'problem/gas_vr0': 0.05, 'time/nlim': 60,
         'output1/dcycle': 60, 'output2/file_type': 'bin', 'output2/bin_double': 'true',
         'output2/variable': 'vet_face', 'output2/dcycle': 60}
    o.update({'%s/nx%d' % (b, a): 8 for b in ('mesh', 'meshblock') for a in (2, 3)})
    sp = {'mesh/x2min': 0.5*np.pi - 0.5*w, 'mesh/x2max': 0.5*np.pi + 0.5*w,
          'mesh/x3max': w, 'mesh/ix2_bc': 'reflect', 'mesh/ox2_bc': 'reflect'}
    cs = dict({'mesh/%sx%d_bc' % (e, d): 'panel' for e in 'io' for d in (2, 3)}, **{
        'mesh/use_spherical_polar': None, 'mesh/use_cubed_sphere': 'true',
        'mesh/x2min': -1.0, 'mesh/x2max': 1.0, 'mesh/x3min': -1.0, 'mesh/x3max': 1.0})
    ca = {'mesh/use_spherical_polar': None, 'mesh/x1min': 0.0, 'mesh/x1max': 0.5,
          'mesh/x2min': 0.0, 'mesh/x2max': 0.5, 'mesh/x3max': 0.5,
          'mesh/ix2_bc': 'periodic', 'mesh/ox2_bc': 'periodic'}
    return o, sp, cs, ca


def t_end_moving(c):
    """open x1 ends of moving gas: a scattering slab 4 deep in 32 cells, the gas at v/c = .005
    along x1, a bath E = 1 at the low end, nothing at the high end, the steady state, on a
    spherical-polar wedge (sp, and spm with the gas at -.005), the cubed sphere (both r = 1000,
    height .5: flat) and a box, against exact transport (make_end_moving_ref.py).  dE: E of
    any cell, dF: the faces' flux at the two ends, relative.  (The gas's 4/3 v E beside the
    lines' own light, which moves with it, at an open end: dE .02)"""
    n, out, ex = 32, {}, np.loadtxt(os.path.join(HERE, 'ref', 'end_moving.txt'))
    o, sp, cs, ca = moving_slab(n)
    arms = (('sp', sp, 0), ('spm', dict(sp, **{'problem/gas_vr0': -0.05}), 1), ('cs', cs, 0),
            ('cart', ca, 0))
    ds = c.runs([('bath_uniform.athinput', g, dict(o, **u), {}) for g, u, _ in arms], c.jobs)
    for (g, _, b), d in zip(arms, ds):
        y, z = ([q[1] for q in vett.read_blocks(vett.bins(d, v)[-1])]
                for v in ('vet', 'vet_face'))
        e = np.mean([q['vet_e'] for q in y], (0, 1, 2))
        h = np.mean([q['vet_fx1'] for q in z], (0, 1, 2))/10.0
        out['dE_' + g] = float(np.max(np.abs(e/ex[b, 1:n+1] - 1.0)))
        # (the output holds the cells' low faces: the last one's flux against the exact line
        # between the ends, F's own loss to the gas)
        x = ex[b, n+1] + (ex[b, n+2] - ex[b, n+1])*np.array([0.0, (len(h) - 1.0)/n])
        out['dF_' + g] = float(np.max(np.abs(h[[0, -1]]/x - 1.0)))
    return out



def t_end_moving_x2(c):
    """open x2 ends of moving gas: an absorbing slab at a T^4 = 1, 4 deep along x2 in a box,
    32 cells, no light from outside, the gas at v/c = +-.005 along x2, the steady state.  d:
    the light that leaves the low end, its part odd in v, against exact transport, relative
    (I = (1 - exp(-t D/u))/D^4, D = gamma (1 - v mu/c), over the directions).  (The gas's
    4/3 v E beside the lines' own light, which moves with it: .24; without it .07, as at x1
    ends in this slab.  The limit, .15, was set after these two were known)"""
    n, b, t, f, h = 32, 0.005, 4.0, [], []
    x, w = np.polynomial.legendre.leggauss(400)
    x, w = 0.5*(x + 1.0), 0.5*w
    o = {'mesh/nx1': 8, 'mesh/nx2': n, 'mesh/nx3': 8, 'mesh/x1max': 0.125, 'mesh/x2min': 0.0,
         'mesh/x2max': 0.5, 'mesh/x3min': 0.0, 'mesh/x3max': 0.125, 'mesh/layout_tile': 8,
         'mesh/ix2_bc': 'outflow', 'mesh/ox2_bc': 'outflow', 'meshblock/nx1': 8,
         'meshblock/nx2': n, 'meshblock/nx3': 8, 'time/nlim': 20, 'time/dt_fixed': 0.05,
         'time/tlim': 1.0e30, 'time/kinematic_momentum': 'velocity',
         'rad_vet/vet_scatter': 'false', 'rad_vet/c_light': 10.0, 'rad_vet/kappa_s': 0.0,
         'rad_vet/kappa_p': 2.0e-6, 'rad_vet/gas_feedback': 'true',
         'rad_vet/implicit_bc_x1min': None, 'rad_vet/implicit_bc_x1max': None,
         'rad_vet/implicit_bc_x2min': 'marshak', 'rad_vet/implicit_bc_x2max': 'marshak',
         'problem/gas_rho': 4.0e6, 'problem/gas_eint': 6.0e6, 'problem/pulse_amp': 0.0,
         'problem/pulse_bg': 1.0, 'output2/variable': 'vet_face'}
    ds = c.runs([('rad_diffusion.athinput', g, dict(o, **{'problem/gas_vy': v*10.0}), {})
                 for g, v in (('p', b), ('m', -b))], c.jobs)
    for v, d in zip((b, -b), ds):
        q = vett.read_bin(vett.bins(d, 'vet_face')[-1])
        f.append(-q['vet_fx2'][:, 0].mean()/10.0)
        y = (1.0 + v*x)/np.sqrt(1.0 - v*v)
        h.append(0.5*np.sum(w*x*(1.0 - np.exp(-t*y/x))/y**4))
    return {'d': float(abs((f[0] - f[1])/(h[0] - h[1]) - 1.0))}


def t_wall_moving(c):
    """gas that crosses a wall with an imposed flux (x1min; the far end open): moving_slab, 40
    deep, on the wedge (sp, and spm with the gas at -.005), the cubed sphere and a box, the
    steady state.  dF: the first cell's own flux, which pushes its gas, against the mean of
    its two faces' fluxes, relative: no more than the light's work lies between them.  (The
    pressure taken to the wall by the lab's flux in place of the gas frame's: dF .26 and, spm,
    .69; a closed wall, no gas through it, needs no such term)"""
    n, out = 32, {}
    o, sp, cs, ca = moving_slab(n)
    o.update({'rad_vet/kappa_s': 2.0e-5, 'rad_vet/implicit_cfl': 80.0,
              'rad_vet/implicit_bc_x1min': 'flux', 'rad_vet/implicit_flux_x1min': 0.12277,
              'rad_vet/implicit_ebath_x1min': None, 'rad_vet/implicit_ebath_x1max': 1.0e-6})
    arms = (('sp', sp), ('spm', dict(sp, **{'problem/gas_vr0': -0.05,
                                            'rad_vet/implicit_flux_x1min': 0.04235})),
            ('cs', cs), ('cart', ca))
    ds = c.runs([('bath_uniform.athinput', g, dict(o, **u), {}) for g, u in arms], c.jobs)
    for (g, _), d in zip(arms, ds):
        f, h = (np.mean([q[1][k] for q in vett.read_blocks(vett.bins(d, v)[-1])], (0, 1, 2))
                for v, k in (('vet', 'vet_f1'), ('vet_face', 'vet_fx1')))
        out['dF_' + g] = float(abs(2.0*f[0]/(h[0] + h[1]) - 1.0))
    return out


def t_lit_wall(c):
    """a lit wall under opaque gas: a bath E = 1 at the inner x1 end of a uniform scattering
    slab 40 deep in 16 cells, the outer end dark, the steady state, on a spherical-polar wedge
    and the cubed sphere (r = 1000, height .5: flat).  Flux and E against the exact slab,
    F = c/3/(40 + 2 x .7104), E = 1 - 3 F/c (t + .7104).  dF: the faces' mean flux; dE_in, dE_out:
    1 - E of the first cell and E of the last, relative.  (The end cells are 2.5 deep: a wall
    taken at the cell's middle gives dF .017, dE_in .34)"""
    n, t, hop, out = 16, 40.0, 0.7104, {}
    o = {'mesh/nx1': n, 'meshblock/nx1': n, 'mesh/x1min': 1000.0, 'mesh/x1max': 1000.5,
         'mesh/use_polar_boundary': 'false', 'rad_vet/kappa_s': 2.0*t/100.0,
         'rad_vet/implicit_cfl': 40.0, 'rad_vet/implicit_ebath_x1max': 1.0e-6,
         'problem/e_out': 0.3, 'problem/gas_teq': None, 'time/nlim': 60, 'output1/dcycle': 60,
         'output2/file_type': 'bin', 'output2/bin_double': 'true',
         'output2/variable': 'vet_face', 'output2/dcycle': 60}
    w = 5.0e-4
    for g, u in (('sp', {'mesh/x2min': 0.5*np.pi - 0.5*w, 'mesh/x2max': 0.5*np.pi + 0.5*w,
                         'mesh/x3max': w, 'mesh/ix2_bc': 'reflect', 'mesh/ox2_bc': 'reflect'}),
                 ('cs', dict({'mesh/%sx%d_bc' % (e, d): 'panel' for e in 'io' for d in (2, 3)},
                             **{'mesh/use_spherical_polar': None,
                                'mesh/use_cubed_sphere': 'true', 'mesh/x2min': -1.0,
                                'mesh/x2max': 1.0, 'mesh/x3min': -1.0, 'mesh/x3max': 1.0}))):
        d = c.run('bath_uniform.athinput', g, dict(o, **u, **{
            '%s/nx%d' % (b, a): 8 for b in ('mesh', 'meshblock') for a in (2, 3)}))
        y, z = ([b[1] for b in vett.read_blocks(vett.bins(d, v)[-1])]
                for v in ('vet', 'vet_face'))
        e = np.mean([b['vet_e'] for b in y], (0, 1, 2))
        h = float(np.mean([b['vet_fx1'] for b in z]))/10.0
        ex = 1.0/3.0/(t + 2.0*hop)
        a = 1.0 - 3.0*ex*(t/n*(np.arange(n) + 0.5) + hop)
        out['dF_' + g] = abs(h/ex - 1.0)
        out['dE_in_' + g] = abs((1.0 - float(e[0]))/(1.0 - a[0]) - 1.0)
        out['dE_out_' + g] = abs(float(e[-1])/a[-1] - 1.0)
    return out


def t_star_dilution(c):
    """a star's light through empty space, 250 shells between a bath of 1 at r = 1 and none
    at r = 8, long characteristics: E by shell against the exact J = (1 - sqrt(1 - 1/r^2))/2 and
    K_rr/J against its own, on a spherical-polar wedge and the whole cubed sphere (the shell
    mean of each).  The lines fill a shell by 0.85 to 1.15 of its volume, and unevenly.
    dE: largest error behind the first shell; dK: rms over the shells"""
    n, out, dirs = 250, {}, []
    o = {'mesh/nx1': n, 'meshblock/nx1': n, 'mesh/x1min': 1.0, 'mesh/x1max': 8.0,
         'mesh/use_polar_boundary': 'false', 'rad_vet/kappa_s': 1.0e-9,
         'rad_vet/c_light': 1.0e6, 'rad_vet/implicit_cfl': 1.0e7,
         'rad_vet/implicit_ebath_x1max': 0.0, 'rad_vet/ray_lc': 'true',
         'rad_vet/ray_lc_old': 0, 'problem/e_out': 1.0e-6, 'time/nlim': 3,
         'output1/dcycle': 3, 'output2/file_type': 'bin', 'output2/bin_double': 'true',
         'output2/variable': 'vet_vet', 'output2/dcycle': 3}
    x = np.linspace(1.0, 8.0, n + 1)
    x = np.linspace(x[:-1], x[1:], 9)      # (means over a shell's volume, Simpson)
    w = x**2*np.array([1, 4, 2, 4, 2, 4, 2, 4, 1])[:, None]
    m = np.sqrt(1.0 - 1.0/x**2)
    J, K = (((q*w).sum(0)/w.sum(0)) for q in (0.5*(1.0 - m), (1.0 - m**3)/6.0))
    for g, k, u in (('sp', 4, {'mesh/x2min': 0.5*np.pi - 0.5, 'mesh/x2max': 0.5*np.pi + 0.5,
                               'mesh/x3max': 1.0, 'mesh/ix2_bc': 'reflect',
                               'mesh/ox2_bc': 'reflect'}),
                    ('cs', 8, dict({'mesh/%sx%d_bc' % (e, d): 'panel' for e in 'io'
                                    for d in (2, 3)}, **{
                        'mesh/use_spherical_polar': None, 'mesh/use_cubed_sphere': 'true',
                        'mesh/x2min': -1.0, 'mesh/x2max': 1.0, 'mesh/x3min': -1.0,
                        'mesh/x3max': 1.0}))):
        d = c.run('bath_uniform.athinput', g, dict(o, **u, **{
            '%s/nx%d' % (b, a): k for b in ('mesh', 'meshblock') for a in (2, 3)}))
        y, z = ([b[1] for b in vett.read_blocks(vett.bins(d, v)[-1])]
                for v in ('vet', 'vet_vet'))
        e = np.mean([b['vet_e'] for b in y], (0, 1, 2))
        kr = np.mean([b['vet_e']*q['vet_d11'] for b, q in zip(y, z)], (0, 1, 2))/e
        out['dE_' + g] = float(np.abs(e/J - 1.0)[1:].max())
        out['dK_' + g] = float(np.sqrt(((kr - K/J)**2).mean()))
        dirs.append(d)
    return dict(out, warnings=warn(*dirs))


def t_lc_equator(c):
    """long characteristics on a wedge whose theta limits are given to 10 digits: the face at the
    equator is then 4.5e-11 off it, and the lines have to meet it like any other.  The shell of
    open_end_sp, uniform at the start, 5 cycles, against the same wedge with all digits:
    largest |dE|/E and |dF_r|/max |F_r| of any cell"""
    x = []
    for n, lim in (('full', (0.5*np.pi - 0.8, 0.5*np.pi + 0.8)),
                   ('ten', (0.7707963268, 2.3707963267))):
        r = c.run('bath_uniform.athinput', n, dict(FOOT, **{
            'mesh/x2min': lim[0], 'mesh/x2max': lim[1],
            'mesh/use_polar_boundary': 'false', 'mesh/nx1': 32,
            'mesh/f_stretch_r': -np.log(5/3), 'meshblock/nx1': 32, 'rad_vet/kappa_s': 0.3,
            'rad_vet/ray_cut_r': 0.003, 'rad_vet/implicit_cfl': 30, 'problem/e_out': 3.0,
            'time/nlim': 5, 'output1/dcycle': 5, 'rad_vet/ray_lc': 'true'}))
        x.append(vett.read_bin(vett.bins(r, 'vet')[-1]))
    a, b = x
    return {'cycle': int(b['cycle']),
            'dE': float(np.abs(b['vet_e']/a['vet_e'] - 1).max()),
            'dF': float(np.abs(b['vet_f1'] - a['vet_f1']).max()/np.abs(a['vet_f1']).max())}


def t_ray_foot_layers(c):
    """the overlap foot on a layered wedge (layer_f 2:1:2), keys as in ray_foot.
    ranks: the closed shell, 4 cycles, 1 | 4 ranks; restart: 4 cycles against 2 + 2, 4
    ranks; uniform: max |E - 1| between two baths of E = 1."""
    o = dict(FOOT, **{'mesh/layer_f': '2:1:2', 'mesh/nx1': 32, 'mesh/layout_tile_x1': 8,
                      'meshblock/nx1': 8, 'meshblock/nx2': 16, 'meshblock/nx3': 16})
    shell = dict(o, **{'mesh/x1max': 2.0, 'mesh/f_stretch_r': -np.log(2.0),
                       'problem/r0': 1.5, 'mesh/layer_x1': '1.25:1.75', 'time/nlim': 4})
    u = c.run('bath_uniform.athinput', 'bath', dict(o, **{
        'mesh/f_stretch_r': -np.log(5.0/3.0), 'mesh/use_polar_boundary': 'false',
        'mesh/layer_x1': '3.5:4.5'}))
    out = dict(restart=restart_pair(c, 'shell_sp.athinput', 4, 2, shell, 4)['maxdiff'])
    a, b = os.path.join(c.dir, 'straight'), c.run('shell_sp.athinput', 'ranks1', shell)
    out.update(ranks=vett.compare_dirs(a, b)[1], warnings=warn(a, b, u),
               uniform=max(float(np.abs(v['vet_e'] - 1.0).max())
                           for f in vett.bins(u, 'vet') for _, v in vett.read_blocks(f)))
    return out


def t_ray_foot_cut(c):
    """a ray cut that moves inward | outward (stored cut above | below the wanted one),
    2 x 2 MeshBlocks on 1 | 4 ranks, the overlap foot:
    thin: a thin wedge at equal radial steps, one MeshBlock along x1; lay: layer_f 2:1:2.
    ranks: largest difference; cuts: stored > wanted.  (Not covered: the band depth per
    shell for the lattice's next ratio: bsg's radii, 256 x 64 x 128, on 2 ranks.)"""
    # (pad 4, thick 0 pinned)
    o = dict(FOOT, **{'rad_vet/implicit_bc_x1max': 'marshak', 'rad_vet/ray_cut_r': 1.0,
                      'time/nlim': 2, 'rad_vet/ray_cut_pad': 4,
                      'rad_vet/ray_cut_thick': 0})
    half = 0.048
    thin = dict(o, **{
        'mesh/nx1': 16, 'meshblock/nx1': 16, 'mesh/nx2': 16, 'mesh/nx3': 16,
        'meshblock/nx2': 8, 'meshblock/nx3': 8, 'mesh/use_grid_stretch_r': 'false',
        'mesh/x1max': 1.05, 'mesh/x2min': 0.5*np.pi - half,
        'mesh/x2max': 0.5*np.pi + half, 'mesh/x3max': 2.0*half, 'problem/r0': 1.025,
        'problem/width': 0.01, 'rad_vet/kappa_s': 6.4})
    lay = dict(o, **{
        'mesh/layer_f': '2:1:2', 'mesh/nx1': 32, 'mesh/layout_tile_x1': 8,
        'meshblock/nx1': 8, 'meshblock/nx2': 16, 'meshblock/nx3': 16, 'mesh/x1max': 2.0,
        'mesh/f_stretch_r': -np.log(2.0), 'problem/r0': 1.5, 'mesh/layer_x1': '1.25:1.75',
        'rad_vet/kappa_s': 0.5})
    out, runs = dict(ranks=0.0, cuts=[]), []
    for tag, d, top in (('thin', thin, 14), ('lay', lay, 30)):
        for now in (top, 0):
            a, b = (c.run('shell_sp.athinput', '%s_overlap%d_np%d' % (tag, now, n),
                          dict(d, **{'rad_vet/ray_cut_now': now}), ranks=n)
                    for n in (1, 4))
            out['ranks'] = max(out['ranks'], vett.compare_dirs(a, b)[1])
            out['cuts'].append('%s>%s' % re.search(
                r'CLEAN ray cut cycle 0 shell (\d+) -> (\d+)',
                open(os.path.join(b, 'run.log')).read()).groups())
            runs += [a, b]
    out['warnings'] = warn(*runs)
    return out


def t_ray_cut_start(c):
    """the lines' light at the ray cut: S - n.grad S/chi of the line's first cell, also
    where the line only clips a corner of it and S jumps to the cell before.  An opaque
    thin wedge (4.8 optical depths a cell), E up and down by 25 % from two cells to the next
    two along theta and phi, one step, the cut at shell 8, then where the step puts it.
    neg: crossings with a negative mean light and cells with J <= 0, all builds."""
    half = 0.048
    o = dict(FOOT, **{
        'rad_vet/implicit_bc_x1max': 'marshak', 'rad_vet/ray_cut_r': 1.0,
        'time/nlim': 1, 'rad_vet/ray_cut_pad': 4, 'rad_vet/ray_cut_thick': 0,
        'mesh/nx1': 16, 'meshblock/nx1': 16, 'mesh/nx2': 16, 'mesh/nx3': 16,
        'meshblock/nx2': 16, 'meshblock/nx3': 16, 'mesh/use_grid_stretch_r': 'false',
        'mesh/x1max': 1.05, 'mesh/x2min': 0.5*np.pi - half,
        'mesh/x2max': 0.5*np.pi + half, 'mesh/x3max': 2.0*half, 'problem/r0': 1.025,
        'problem/width': 1.0, 'rad_vet/kappa_s': 15.5, 'problem/lat_amp': 0.5,
        'problem/lat_l2': 8, 'problem/lat_l3': 4,
        'rad_vet/ray_lc': 'true', 'rad_vet/ray_lc_ang': 0.3})
    d = c.run('shell_sp.athinput', 'run', dict(o, **{'rad_vet/ray_cut_now': 8}))
    log = open(os.path.join(d, 'run.log')).read()
    neg = sum(int(v) for v in re.findall(r'mean light < 0 in (\d+)', log) +
              re.findall(r'told J <= 0 in (\d+)', log))
    return dict(neg=neg, warnings=warn(d),
                cut='%s>%s' % re.search(r'CLEAN ray cut cycle 0 shell (\d+) -> (\d+)',
                                        log).groups())


def t_order_ray_cut(c):
    """second order in time in the shells that the ray cut walks through (RayShares: a shell
    goes over from the diffusion limit to the lines little by little).  A front from a bath
    of 3 into opaque gas, a spherical-polar wedge and the whole cubed sphere (columns all
    alike: as few as the mesh takes), 8 steps to start, then the time of 8 more in 16, 32
    and 64 steps, the cut on its way down (cuts).  order: the smallest one of E in shells
    16 to 20.  (Over at once at the cut: 1.4 and 1.2.)"""
    out, dirs = {}, []
    o = {**SHUT, 'mesh/use_polar_boundary': 'false', 'mesh/use_grid_stretch_r': 'true',
         'mesh/f_stretch_r': -np.log(5.0/3.0), 'mesh/nx1': 32, 'meshblock/nx1': 32,
         'mesh/nx2': 8, 'mesh/nx3': 8, 'meshblock/nx2': 8, 'meshblock/nx3': 8,
         'rad_vet/verbose': 1,
         'rad_vet/kappa_s': 0.3, 'rad_vet/ray_cut_pad': 2, 'rad_vet/implicit_cfl': 5,
         'rad_vet/implicit_ebath_x1max': 3.0, 'rad_vet/newton_conv_max': 1.0e-11,
         'rad_vet/solver_tol': 1.0e-12, 'time/nlim': 8, 'time/ndiag': 1,
         'output9/file_type': 'rst', 'output9/dcycle': 8}
    for g, u in (('sp', {'mesh/x2min': 0.5*np.pi - 0.1, 'mesh/x2max': 0.5*np.pi + 0.1,
                         'mesh/x3max': 0.2, 'mesh/ix2_bc': 'periodic',
                         'mesh/ox2_bc': 'periodic', 'mesh/nx2': 4, 'mesh/nx3': 4,
                         'meshblock/nx2': 4, 'meshblock/nx3': 4}),
                 ('cs', dict({'mesh/%sx%d_bc' % (e, d): 'panel' for e in 'io'
                              for d in (2, 3)}, **{
                     'mesh/use_spherical_polar': None, 'mesh/use_cubed_sphere': 'true',
                     'mesh/x2min': -1.0, 'mesh/x2max': 1.0, 'mesh/x3min': -1.0,
                     'mesh/x3max': 1.0}))):
        a = c.run('bath_uniform.athinput', 'start_' + g, dict(o, **u))
        dt = float(re.findall(r'cycle=\d+ time=\S+ dt=(\S+)',
                              open(os.path.join(a, 'run.log')).read())[-1])
        rst = os.path.relpath(sorted(vett.glob_rst(a))[-1], os.path.join(c.dir, 'x'))
        e = []
        for k in (2, 4, 8):
            d = c.run('bath_uniform.athinput', '%s_dt%d' % (g, k),
                      {'time/dt_fixed': repr(dt/k), 'time/nlim': 8 + 8*k,
                       'output1/dcycle': 8*k, 'output9/dcycle': 1000}, restart=rst)
            e.append(np.stack([b[1]['vet_e'][..., 16:21] for b in
                               vett.read_blocks(vett.bins(d, 'vet')[-1])]))
        q = [np.sqrt(((x - y)**2).mean((0, 1, 2))) for x, y in zip(e, e[1:])]
        out['order_' + g] = float(np.log2(q[0]/q[1]).min())
        out['cuts_' + g] = len(re.findall(r'CLEAN ray cut cycle', open(os.path.join(
            d, 'run.log')).read()))
        dirs += [a, d]
    return dict(out, warnings=warn(*dirs))


def t_ray_cut_restart(c):
    """a ray cut that moves during the run, each with a restart across it, on an opaque
    spherical-polar wedge; largest difference of the dumps.  drop: light of 3 over
    a bath of 1, a flux poured in below, so the cut falls to shell 0 in the first step, whose
    redos put the first light back into a store that was re-made below it (drop_from,
    drop_to: its first shells before and after, from above 0 to 0: which shell it starts
    from is the ray cut's; a read past the store's end stopped the run); 2 + 2
    steps on 2 x 2 MeshBlocks, the restart on 2 ranks.  down: a front that drives the cut
    down shell by shell (moves: how many in steps 1 to 7) through 4 MeshBlocks along x1,
    4 + 4, the restart on 2 ranks.  rise: from down's file at step 4 with the cut
    set to shell 0, so it rises at once (rises), restarted once more 2 steps later."""
    o = dict(FOOT, **SHUT, **{
        'mesh/use_polar_boundary': 'false', 'mesh/f_stretch_r': -np.log(5.0/3.0),
        'mesh/nx1': 32, 'meshblock/nx1': 32, 'meshblock/nx2': 16, 'meshblock/nx3': 16,
        'mesh/layout_tile_x1': 8, 'rad_vet/verbose': 1, 'rad_vet/kappa_s': 0.3,
        'rad_vet/ray_cut_pad': 2})
    x1 = {'meshblock/nx1': 8, 'meshblock/nx2': 32, 'meshblock/nx3': 32}
    deck, out = 'bath_uniform.athinput', {}

    def log(d, what):
        return re.findall(what, open(os.path.join(d, 'run.log')).read())

    def rst(d, n):   # (the restart file of step n, one per step from 0 on)
        return os.path.relpath(sorted(vett.glob_rst(d))[n], os.path.join(c.dir, 'x'))

    def pair(name, q, n, m, ranks):
        q = dict(q, **{'output9/file_type': 'rst', 'output9/dcycle': 1})
        a = c.run(deck, name, dict(q, **{'time/nlim': n}))
        b = c.run(deck, name + '_rst', {'time/nlim': n, 'output9/dcycle': 1000},
                  restart=rst(a, m), ranks=ranks)
        out[name] = vett.compare_dirs(a, b, last_only=True)[1]
        return a

    a = pair('drop', dict(o, **dict(POUR, **{'problem/e_out': 3.0,
                                             'rad_vet/implicit_cfl': 30})), 4, 2, 2)
    out['drop_from'], out['drop_to'] = map(int, log(
        a, r'CLEAN ray TD re-make cycle 0 base (\d+) -> (\d+)')[0])
    a = pair('down', dict(o, **{'rad_vet/implicit_ebath_x1max': 3.0,
                                'rad_vet/implicit_cfl': 5}, **x1), 8, 4, 2)
    out['moves'] = len(log(a, r'CLEAN ray cut cycle [1-7] shell'))
    b = c.run(deck, 'rise', {'time/nlim': 8, 'rad_vet/ray_cut_now': 0,
                             'rad_vet/ray_td_base': 0}, restart=rst(a, 4))
    out['rises'] = '%s>%s' % log(b, r'CLEAN ray cut cycle 4 shell (\d+) -> (\d+)')[0]
    d = c.run(deck, 'rise_rst', {'time/nlim': 8, 'output9/dcycle': 1000},
              restart=rst(b, 2))
    out['rise'] = vett.compare_dirs(b, d, last_only=True)[1]
    c.join()   # (the restarts have read their files)
    for q in (a, b, os.path.join(c.dir, 'drop')):
        for f in vett.glob_rst(q):
            os.remove(f)
    return out


def t_ray_retry(c):
    """long characteristics: a step that is tried again finds its old light whole.  ray_cut_restart's
    front, whose cut walks down shell by shell through 4 MeshBlocks along x1; the first
    two attempts of the cycle in which it moves (n, the first one from 3 on, told by the
    run without a failure) fail at their end, each time after the build that takes the
    light of two steps before, and dt is halved (retries).  With what a failed attempt
    leaves of the light set to NaN before the next (diff_poison), on 2 ranks (diff_ranks)
    and after a restart from the end of that step (diff_restart): bitwise.  moves: the
    cut's moves told in cycle n, all attempts.  once: a third run whose stage 1 fails,
    before the build, tried again at the same dt: as no failure (diff_stage1)."""
    o = dict(FOOT, **SHUT, **{
        'mesh/use_polar_boundary': 'false', 'mesh/f_stretch_r': -np.log(5.0/3.0),
        'mesh/nx1': 32, 'meshblock/nx1': 8, 'mesh/layout_tile_x1': 8,
        'rad_vet/verbose': 1, 'rad_vet/kappa_s': 0.3, 'rad_vet/ray_cut_pad': 2,
        'rad_vet/implicit_ebath_x1max': 3.0, 'rad_vet/implicit_cfl': 5, 'time/nlim': 8,
        'time/dt_retry': 'true', 'rad_vet/ray_lc': 'true', 'rad_vet/ray_lc_ang': 0.3})
    nan, deck = {'rad_vet/dbg_poison': 'nan'}, 'bath_uniform.athinput'
    s = c.run(deck, 'straight', o)
    n = min([int(x) for x in re.findall(r'CLEAN ray cut cycle (\d+) shell', open(
        os.path.join(s, 'run.log')).read()) if int(x) > 2] or [4])
    f = {'time/dt_retry_force_cycle': n, 'time/dt_retry_force_fac': 0.5,
         'time/dt_retry_force_n': 2}
    g = c.run(deck, 'stage1', dict(o, **{
        'time/dt_retry_force_cycle': n, 'time/dt_retry_force_fac': 1.0,
        'time/dt_retry_force_stage': 1}))
    a = c.run(deck, 'retry', dict(o, **f, **{'output9/file_type': 'rst',
                                            'output9/dcycle': n + 1}))
    b = c.run(deck, 'poison', dict(o, **f, **nan))
    p = c.run(deck, 'ranks', dict(o, **f, **nan), ranks=2)
    r = c.run(deck, 'rst', {'time/nlim': 8, 'output9/dcycle': 1000, 'rad_vet/dbg_poison':
                            'nan'}, ranks=2, restart=os.path.relpath(
                                sorted(vett.glob_rst(a))[1], os.path.join(c.dir, 'x')))
    c.join()   # (r has read its file)
    for x in vett.glob_rst(a):
        os.remove(x)
    log = open(os.path.join(a, 'run.log')).read()
    fin = all(np.isfinite(vett.last_bin(d, 'vet')['vet_e']).all() for d in (a, b, p, r))

    def df(x, y, q=False):
        return vett.compare_dirs(x, y, last_only=q)[1]
    return dict(finite=int(fin), retries=log.count('DT_RETRY cycle=%d ' % n),
                moves=len(re.findall(r'CLEAN ray cut cycle %d shell' % n, log)),
                diff_poison=df(a, b), diff_ranks=df(a, p), diff_restart=df(a, r, True),
                diff_stage1=df(s, g), dE=df(s, a))


def t_lc_room(c):
    """long characteristics: what the ranks send lies in shared memory (LcData::rv), one user after the
    other.  ray_retry's front in 2 x 2 MeshBlocks, turning gas (the source with velocities),
    the lines made anew with every move of the cut (moves: how often), 8 steps, stored and
    static light on 1, 2 and 4 ranks: with NaN in that memory whenever a user is done
    (dbg_poison) as without, bitwise (old3_r1, ..)."""
    o = dict(FOOT, **SHUT, **{
        'mesh/use_polar_boundary': 'false', 'mesh/f_stretch_r': -np.log(5.0/3.0),
        'mesh/nx1': 32, 'meshblock/nx1': 32, 'mesh/nx2': 16, 'mesh/nx3': 16, 'meshblock/nx2': 8,
        'meshblock/nx3': 8, 'rad_vet/verbose': 1, 'rad_vet/kappa_s': 0.3,
        'rad_vet/ray_cut_pad': 1, 'rad_vet/implicit_ebath_x1max': 3.0,
        'rad_vet/implicit_cfl': 5, 'time/nlim': 8,
        'time/evolution': 'kinematic', 'hydro/rsolver': 'advect',
        'rad_vet/gas_feedback': 'true', 'problem/gas_rot': 0.01,
        'rad_vet/ray_lc': 'true', 'rad_vet/ray_lc_ang': 0.3})
    ds = {}
    for old in (3, 0):
        k = dict(o, **{'rad_vet/ray_lc_old': old})
        ds[old] = [c.run('bath_uniform.athinput', 'old%d' % old, k)] + [
            c.run('bath_uniform.athinput', 'old%d_nan%d' % (old, r),
                  dict(k, **{'rad_vet/dbg_poison': 'nan'}), ranks=r) for r in (1, 2, 4)]
    out, fin = {}, True
    for old, (a, *b) in ds.items():
        fin = fin and np.isfinite(vett.last_bin(a, 'vet')['vet_e']).all()
        log = open(os.path.join(a, 'run.log')).read()
        out['moves%d' % old] = len(re.findall(r'CLEAN ray TD re-make cycle .*new lines', log))
        for r, d in zip((1, 2, 4), b):
            out['old%d_r%d' % (old, r)] = vett.compare_dirs(a, d)[1]
    return dict(finite=int(fin), **out)


def t_rot_equil_cs(c):
    """the closed cubed-sphere shell, uniform, opaque, gas in equilibrium with E, one
    cycle with and without a solid-body rotation about z (beta <= 0.03): on spherical
    polar the rotation leaves E unchanged (0); on the cubed sphere it may change E by the
    mesh's discretisation only.  de: max |E_rot - E_static|/E0.  (PredictState took
    the Cartesian |m|^2 of the covariant momenta: the rays' source T off by O(c KE).)
    kappa_f = kappa_s = 0: the rays' chi = 0 (a void for the rays, kappa_P = 1000 for the
    gas); their S = E0 + X/chi was not finite at cycle 0 (BOARD 1c) before the rays' chi
    floor of 1e-10 optical depths per cell."""
    o = {'problem/lat_amp': 0, 'problem/rho_lat_amp': 0, 'problem/gas_vr': 0,
         'problem/e_amp': 0, 'problem/gas_teq': 'true', 'problem/e_out': 6.25e-6,
         'rad_vet/kappa_p': 1000, 'rad_vet/kappa_f': 0, 'rad_vet/kappa_s': 0,
         'time/nlim': 1,
         'output2/variable': 'hydro_w'}
    e = [np.array([x['vet_e'] for _, x in vett.read_blocks(vett.bins(
         d, 'vet')[-1])]) for d in c.runs([('shell_cs.athinput', 'r%d' % n, dict(o, **{
             'problem/gas_rot': g}), {}) for n, g in ((0, 0.0), (1, 0.1))])]
    return dict(de=float(np.abs(e[1] - e[0]).max()/6.25e-6))


def t_init_flux_cs(c):
    """the cubed-sphere shell in the moving radiative equilibrium of a solid-body
    rotation (rad_eq_boost: F = (4/3) v E, tangential), one cycle: uniform E, so F stays.
    df: max |F_end - F_0|/max |F_0| of the cells' F (frame of y), 0.02 optical depths
    across the shell (without any, light between the two mirrors has no steady state: 56
    to 60 passes of the lines instead of 5); the two faults give 0.050 and 0.094;
    df_thick: the same, opaque (kappa_P = kappa_F = 1000; with kappa_F = 0 the flux is
    not coupled and no equilibrium holds it).  (The
    cycle-0 faces took F_theta, F_phi as face normals, and the u0 exchange turned the
    frame-of-y (F2, F3) as a panel pair across seams.)"""
    o = {'problem/lat_amp': 0, 'problem/rho_lat_amp': 0, 'problem/gas_vr': 0,
         'problem/e_amp': 0, 'problem/gas_rot': 0.3, 'problem/rad_eq_boost': 'true',
         'problem/gas_temp': 0.05, 'rad_vet/kappa_p': 0, 'rad_vet/kappa_s': 0,
         'time/nlim': 1,
         'output2/variable': 'hydro_w'}
    out = {}
    # df_thick: opaque, kappa_P = kappa_F = 1000 (the equilibrium F0 = 0 holds the F)
    for tag, q in (('df', {'rad_vet/kappa_p': 0.01, 'rad_vet/kappa_f': 0.01}),
                   ('df_thick', {'rad_vet/kappa_p': 1000,
                                 'rad_vet/kappa_f': 1000})):
        f = vett.bins(c.run('shell_cs.athinput', tag, dict(o, **q)), 'vet')
        a, b = [np.array([[x['vet_f%d' % n] for _, x in vett.read_blocks(g)]
                          for n in (1, 2, 3)]) for g in (f[0], f[-1])]
        out[tag] = float(np.abs(b - a).max()/np.abs(a).max())
    return out


def t_thin_share_moving(c):
    """uniform light at rest with opaque moving gas and a thin share of 1/2 everywhere
    (closure_w_c0 = -1, c1 = 1), slab (v = 0.01 c, cell depth 100, 20 cycles) and cubed
    sphere (solid-body rotation about x: no L_z, so the rings' L_z return takes no part;
    one cycle): F is that of a thin share of 1 (c0 = -2, c1 = -1), whose row is F = c E g
    of the rays.  df: max |F - F_1|/max |F_1| of the cells' F at the end.  (The thin
    share's part of the F row had the gas's a E twice: F up to 1.5 times F_1.)  The cells
    at a reflecting x1 face (the cubed sphere's shell walls) are not in df: their F row's
    target is the mean of their faces' energy fluxes, the wall's 0 (HrRow::WallTarget,
    every geometry), not c E g at either share, so the two runs differ
    there by construction; df_wall reports them."""
    sl = {'rad_vet/kappa_p': 100/1.2, 'time/nlim': 20}
    cs = {'problem/lat_amp': 0, 'problem/rho_lat_amp': 0, 'problem/gas_vr': 0,
          'problem/e_amp': 0, 'problem/rad_eq_boost': 'true', 'problem/gas_temp': 0.05,
          'problem/gas_rot_axis': '1,0,0', 'rad_vet/kappa_p': 1000,
          'rad_vet/kappa_f': 1000, 'rad_vet/kappa_s': 0, 'time/nlim': 1}
    out = {}
    for tag, deck, o in (('slab', 'rad_advect_uniform.athinput', sl),
                         ('cs', 'shell_cs.athinput', cs)):
        f = []
        for n, w in (('', (-1, 1)), ('_1', (-2, -1))):
            d = c.run(deck, tag + n, dict(o, **{'rad_vet/closure_w_c0': w[0],
                                                'rad_vet/closure_w_c1': w[1]}))
            bl = vett.read_blocks(vett.bins(d, 'vet')[-1])
            f.append(np.array([[x['vet_f%d' % q] for _, x in bl] for q in (1, 2, 3)]))
            out['warnings_' + tag + n] = warn(d)
            # (the cells at a reflecting x1 face: the first / last x1 cell of the
            # blocks on the mesh's x1 ends, where the deck's x1 bc is reflect)
            dk = vett.parse_deck_text(open(os.path.join(d, 'in.athinput')).read())
            rf = [dk.get('mesh', {}).get(k) == 'reflect' for k in ('ix1_bc', 'ox1_bc')]
            lo = min(e[0] for e, _ in bl)
            hi = max(e[1] for e, _ in bl)
            wall = np.zeros(f[-1].shape[1:], dtype=bool)
            for m, (e, _) in enumerate(bl):
                wall[m, :, :, 0] |= rf[0] and e[0] == lo
                wall[m, :, :, -1] |= rf[1] and e[1] == hi
        dfa, sc = np.abs(f[0] - f[1]), np.abs(f[1]).max()
        out['df_' + tag] = float(dfa[:, ~wall].max()/sc)
        if wall.any():
            out['df_wall_' + tag] = float(dfa[:, wall].max()/sc)
    return out


# ---------------------------------------------------------------------------------------
# radiation-acoustic waves in every trapping regime

# tag, P_rad/P_gas, x = tau_cell c_eq/c (grid-scale trapping), signal-speed taper
RADWAVE = (
    ('thin', 10.0, 0.01, 'true'), ('thin_old', 10.0, 0.01, 'false'),
    ('mid', 100.0, 0.1, 'true'), ('one', 10.0, 1.0, 'true'), ('trapped', 1.0, 100.0,
                                                              'true'),
    ('mid_phase', 100.0, 0.1, 'phase'), ('one_phase', 10.0, 1.0, 'phase'))


def radwave_fit(d, amp):
    """omega of the k = 1 mode of a radwave run: drho = A e^{-i w t} + B e^{-g t} (the
    acoustic and the non-propagating entropy mode), dv = V e^{-i w t}; joint fit."""
    k, ts, ar, av = 2.0*np.pi, [], [], []
    for f in vett.bins(d, 'hydro_w'):
        h = vett.read_bin(f)
        e = np.exp(-1j*k*vett.cell_centres(d)[0])
        ts.append(h['time'])
        ar.append(2.0*np.mean((h['dens'].mean(axis=(0, 1)) - 1.0)*e)/amp)
        av.append(2.0*np.mean(h['velx'].mean(axis=(0, 1))*e)/amp)
    ts, ar, av = np.array(ts), np.array(ar), np.array(av)
    w0 = complex(-np.polyfit(ts, np.unwrap(np.angle(av)), 1)[0],
                 np.polyfit(ts, np.log(np.abs(av)), 1)[0])

    def res(p):
        w, A, V, B = p[0] + 1j*p[1], p[2] + 1j*p[3], p[4] + 1j*p[5], p[6] + 1j*p[7]
        ea, sc = np.exp(-1j*w*ts), np.exp(w.imag*ts)   # relative to the decaying envelope
        return np.concatenate([((A*ea + B*np.exp(-p[8]*ts) - ar)/sc/abs(ar[0])
                                ).view(float),
                               ((V*ea - av)/sc/abs(av[0])).view(float)])
    p, _ = vett.lm_fit(res, [w0.real, w0.imag, ar[0].real, ar[0].imag, av[0].real,
                             av[0].imag, 0.0, 0.0, 0.1])
    return complex(p[0], p[1])


def t_radwave(c):
    """linear radiation-acoustic wave (80 x 4 cells, amplitude 1e-3, the exact eigenmode,
    2 periods, cfl 0.3; the thin wave decays by e^-9, so at 1e-6 it ends below the solver
    tolerance): phase speed and damping rate against the analytic root, from the optically
    thin (x = 0.01 on 64 cells) to the trapped (x = 100) regime; 'thin_old' runs without
    hydro/rad_signal_speed_diff, for the time-step gain; '*_phase' with
    hydro/rad_signal_speed_phase (in-phase weight 1 - exp(-x^2))."""
    cl, n, amp = 1.0e3, 80, 1.0e-3
    out = {'err_cph': [], 'err_damp': [], 'damp': [], 'warnings': 0}
    dt, runs = {}, []
    for tag, prat, x, diff in RADWAVE:
        ceq = vett.radwave_root(prat, 1.0, cl)[3]
        kap = x*cl*64/ceq                    # tau_cell = kappa h = x c / c_eq on 64 cells
        w, ar, eig, _ = vett.radwave_root(prat, kap, cl)
        tl = 2.0*2.0*np.pi/w.real
        o = {'mesh/nx1': n, 'meshblock/nx1': n, 'time/cfl_number': 0.3, 'time/tlim': tl,
             'hydro/rad_signal_speed': 'true',
             'hydro/rad_signal_speed_diff': 'false' if diff == 'false' else 'true',
             'rad_vet/c_light': cl, 'rad_vet/arad': ar, 'rad_vet/implicit_cfl': -1.0,
             'problem/radwave_amp': amp, 'output2/dt': tl/32}
        if tag.endswith('_old'):   # (its steps are 1/3 as long, and only dt is read)
            o['time/tlim'] = tl/16
        if diff == 'phase':
            o['hydro/rad_signal_speed_phase'] = 'true'
        else:
            o['hydro/rad_signal_speed_phase'] = 'false'
        o.update({'rad_vet/kappa_' + s: kap for s in 'pef'})
        o.update({'problem/' + kk: v for kk, v in eig.items()})
        runs.append((tag, w, c.run('wave_cart.athinput', tag, o)))
    for tag, w, d in runs:
        out['warnings'] += warn(d)
        h = vett.last_bin(d, 'hydro_w')
        dt[tag] = h['time']/h['cycle']
        if tag.endswith('_old'):
            continue
        wm = radwave_fit(d, amp)
        out['err_cph'].append(float(abs(wm.real/w.real - 1.0)))
        out['err_damp'].append(float(abs(wm.imag - w.imag)/wm.real))   # per radian
        out['damp'].append(float(-wm.imag/w.real))                     # > 0: decays
    out['dt_gain'] = float(dt['thin']/dt['thin_old'])
    out['dt_gain_phase'] = [float(dt['mid_phase']/dt['mid']),
                            float(dt['one_phase']/dt['one'])]
    return out


# ---------------------------------------------------------------------------------------
# phi mirror symmetry on narrow wedges

def t_wedge_sym(c):
    """the closed shell at rest and spherically symmetric (no rotation, no lateral mode)
    on phi wedges of 20, 3.7 and 7.3 deg; the wedge-mean F_phi must vanish: fphi = max
    over the 9 dumps (cycles 0 .. 8) of |sum F3| / sum |F1|, the net sideways flux over
    the outward one (one sample swings with the solver settings).
    The same shell made theta-periodic (20 deg wedge), vet_gd_theta_seam_sym: the seam
    face from both sides (the equatorial mirror), fth = |sum F_theta| / sum |F_r|.
    fth_rot: the theta-periodic 30 deg wedge turning about z.
    gross: the largest sum |F3| or |F_theta| over the outward flux of any dump: what the
    stage solves left unsolved (40 times more when a stage ends with rows unsolved)."""
    o = {'time/nlim': 8, 'problem/gas_rot': 0.0, 'problem/lat_amp': 0.0,
         'output1/dcycle': 1}
    out = {'fphi': [], 'warnings': 0, 'gross': 0.0}

    def fmax(d, f):   # max over the dumps of |sum f| / sum |F1|
        s = [(abs(m[f].sum()), np.abs(m[f]).sum(), np.abs(m['vet_f1']).sum() or 1.0)
             for m in map(vett.read_bin, vett.bins(d, 'vet'))]
        out['gross'] = max(out['gross'], float(max(g/r for a, g, r in s)))
        return float(max(a/r for a, g, r in s))
    for tag, w in (('w20', np.pi/9), ('w3.7', 0.064), ('w7.3', 0.128)):
        d = c.run('shell_sp.athinput', tag, dict(o, **{'mesh/x3max': w}))
        out['fphi'].append(fmax(d, 'vet_f3'))
        out['warnings'] += warn(d)
    th = dict(o, **{'mesh/x3max': np.pi/9, 'mesh/ix2_bc': 'periodic',
                    'mesh/ox2_bc': 'periodic'})
    d = c.run('shell_sp.athinput', 'th20', th)
    out['fth'] = fmax(d, 'vet_f2')
    out['warnings'] += warn(d)
    r = dict(th, **{'mesh/x3max': np.pi/6,
                    # (tight solves: at the default tolerance the iterate is mirror-
                    # symmetric only to the time error)
                    **TIGHT})
    d = c.run('shell_sp.athinput', 'th30rot', dict(r))
    out['fth_rot'] = fmax(d, 'vet_f2')
    out['warnings'] += warn(d)
    return out


# ---------------------------------------------------------------------------------------
# floors with a general EOS: the floor energy is paid from the radiation

def t_floor_pay(c):
    """the closed shell with hydro/eos = general (cgs units = code units) and a
    temperature floor just above the gas temperature, so the floor raises T in most cells
    every cycle; hydro/floor_pay = rad_column pays that energy from the radiation of the
    same column.  dE: total-energy drift from t = 0 (the initial conversion's floor energy
    is paid before the t = 0 output; dE0 = the t = 0 -> 1 step alone); paid / unpaid:
    floor energy over the run (floor_audit); given: what floors took from the gas and gave
    to the radiation (a floor only adds: round-off).  The ekin run: hydro/floor_from_ekin = true
    with a velocity ceiling below the shell's speeds (vceil 1.2e-2): the ceiling's kinetic
    energy becomes heat, phi momentum kept (L_z): ekin_dE, ekin_dM, ekin_dLz as
    conservation_sp.  worst_lines / worst_bitwise: the same run with
    hydro/floor_audit_worst prints its cells and leaves the history bitwise."""
    g = {'hydro/eos': 'general', 'units/length_cgs': 1.0, 'units/mass_cgs': 1.0,
         'units/time_cgs': 1.0}
    o = dict(g, **{'hydro/tfloor': 1.00001e-4, 'hydro/floor_pay': 'rad_column',
                   'hydro/floor_pay_skip': 'true', 'hydro/dfloor_flux_limit': 'true'})
    d, dw, d_fl, d_cart, d_ek = c.runs([
        ('shell_sp.athinput', 'run', dict(o, **{'hydro/floor_audit': 1}), {}),
        ('shell_sp.athinput', 'worst', dict(o, **{
            'hydro/floor_audit': 1, 'hydro/floor_audit_worst': 'true'}), {}),
        ('shell_sp.athinput', 'ekin_floor', dict(o, **{
            'time/nlim': 100, 'time/tlim': 1e9, 'hydro/floor_from_ekin': 'true'}), {}),
        ('wave_cart.athinput', 'ekin_cart', dict(g, **{
            'mesh/nx1': 32, 'meshblock/nx1': 32, 'mesh/nx2': 8, 'meshblock/nx2': 8,
            'mesh/x2max': 0.25, 'time/nlim': 30, 'time/tlim': 1e9, 'hydro/tfloor': 1.0001,
            'hydro/floor_from_ekin': 'true',
            'mesh/layout_invariant_mode': 'block', 'output9/file_type': 'hst',
            'output9/dt': 1e-12, 'output9/data_format': '%24.16e'}), {}),
        ('shell_sp.athinput', 'ekin', dict(g, **{
            'time/nlim': 16, 'hydro/floor_from_ekin': 'true', 'hydro/vceil': 1.2e-2}),
         {})])
    u = os.path.join(d, 'sp.user.hst')
    e = hst_col(u, 'Eg') + hst_col(u, 'Er')
    log = open(os.path.join(d, 'run.log')).read()
    pay = [[float(x) for x in m] for m in
           re.findall(r'floor_audit cycle \d+ pay: paid (\S+) unpaid (\S+) '
                      r'given_to_rad (\S+)', log)]
    out = dict(dE=rel_drift(e), dE0=float(abs(e[1] - e[0])/e[0]),
               paid=sum(p[0] for p in pay), unpaid=sum(p[1] for p in pay),
               given=sum(p[2] for p in pay),
               warnings=vett.warnings(log))
    out['worst_lines'] = open(os.path.join(dw, 'run.log')
                              ).read().count('floor_audit_worst')
    out['worst_bitwise'] = all(open(os.path.join(d, f), 'rb').read() ==
                               open(os.path.join(dw, f), 'rb').read()
                               for f in ('sp.user.hst', 'sp.hydro.hst'))
    # floor_from_ekin holds cells at e(rho, tfloor) to round-off: FOFC's flag of such a
    # cell and of its ghost image must agree across the phi wrap (fofc_flag_exchange)
    u = os.path.join(d_fl, 'sp.user.hst')
    e = hst_col(u, 'Eg') + hst_col(u, 'Er')
    out['ekin_floor_dE'] = rel_drift(e)
    out['ekin_floor_dM'] = rel_drift(hst_col(os.path.join(d_fl, 'sp.hydro.hst'), 'mass'))
    # Cartesian, periodic: the ghost's phi_hat (the L_z part floor_from_ekin keeps) is its
    # owner's across the wrap: mass exact
    out['ekin_cart_dM'] = rel_drift(hst_col(os.path.join(d_cart, 'rw.hydro.hst'), 'mass'))
    out.update({'ekin_' + k: v for k, v in am_budget(d_ek, 'sp').items() if k != 'dLz_gr'})
    out['warnings'] += warn(d_ek)
    return out


def floormom(d):
    """the CLEAN FLOORMOM lines of run dir d: {cycle (-1: initial): (text, summed dp)}"""
    out = {}
    for n, t in re.findall(r'CLEAN FLOORMOM (?:cycle )?(\w+):(.*)',
                           open(os.path.join(d, 'run.log')).read()):
        dp = [[float(x) for x in m] for m in re.findall(r' dp (\S+) (\S+) (\S+)', t)]
        out[-1 if n == 'initial' else int(n)] = (t, np.sum(dp, axis=0))
    return out


def t_floor_momentum(c):
    """the momentum ledger of the inversions' floors (CLEAN FLOORMOM) against the momentum
    the gas lost.  box_*: a periodic 8^3 Cartesian box of sound waves (amplitude 0.2,
    radiation and opacity negligible: without floors P is round-off), 8 cycles: per cycle
    |P(n+1) - P(n) - ledger| / sum |p_gas|.  ekin: floor_from_ekin and a temperature floor
    on waves along z (phi_hat of the kept L_z is not periodic, so not along x, y); both:
    with vceil too; vceil: without floor_from_ekin, along the diagonal.  box_min: the
    smallest of the arms' largest removed momentum per cycle.  exch_ratio: ekin with the
    radiation's energy exchange (arad, kappa = 1: P is not round-off), its largest
    residual over that of the same run without floors (a flux state's floors, put back,
    not booked).  sp_init, cs_init: the rotating expanding shells at t = 0, with and
    without vceil = 0.5: the ledger's p_r against the dumps'.  restart (8 + 8), forced
    dt_retry and 1 vs 2 MeshBlocks: the same lines"""
    g = {'hydro/eos': 'general', 'units/length_cgs': 1.0, 'units/mass_cgs': 1.0,
         'units/time_cgs': 1.0}
    n, out = 8, {}
    o = dict(g, **{'mesh/nghost': 3, 'mesh/nx1': n, 'mesh/nx2': n, 'mesh/nx3': n,
                   'meshblock/nx1': n, 'meshblock/nx2': n, 'meshblock/nx3': n,
                   'mesh/x3max': 1.0, 'mesh/layout_tile': n, 'time/tlim': 1e30,
                   'time/nlim': 8, 'problem/radwave_eig': 'false',
                   'problem/radwave_amp': 0.2, 'rad_vet/arad': 1e-12,
                   'hydro/floor_pay': 'none', 'output1/variable': 'hydro_u',
                   'output1/dcycle': 1, 'output2/dcycle': 1000000})
    o.update({'rad_vet/kappa_' + s: 1e-12 for s in 'pef'})
    ek, vc = {'hydro/floor_from_ekin': 'true', 'hydro/tfloor': 0.95}, {'hydro/vceil': 0.1}
    rm = []
    hot = {'rad_vet/arad': 1.0, 'rad_vet/kappa_p': 1.0, 'rad_vet/kappa_e': 1.0}
    box = {t: c.run('wave_cart.athinput', t, dict(o, **dict(k, **{
        'problem/radwave_dir': w}))) for t, w, k in (
            ('ekin', 'x3', ek), ('both', 'x3', dict(ek, **vc)),
            ('vceil', 'xyz', dict(vc, **{'hydro/floor_audit': 1})),
            ('exch0', 'x3', hot), ('exch', 'x3', dict(ek, **hot)))}
    o = dict(g, **{'hydro/floor_from_ekin': 'true', 'output2/variable': 'hydro_u',
                   'time/nlim': 1, 'problem/gas_rho': 1.0, 'problem/gas_temp': 0.5,
                   'problem/e_out': 1.0, 'problem/r0': 2.0, 'problem/width': 0.3,
                   'problem/gas_rot': 0.3, 'problem/gas_vr': 0.2,
                   'problem/lat_amp': 0.0, 'mesh/x1max': 3.0})
    init = {(m, v): c.run('shell_%s.athinput' % m, '%s_%g' % (m, v), dict(
        o, **{'hydro/vceil': v}, **({'problem/rho_lat_amp': 0.0} if m == 'cs' else {})))
        for m in ('sp', 'cs') for v in (0.0, 0.5)}   # (rho_lat_amp: read on cs only)
    o = dict(LZ_KEYS, **{'hydro/tfloor': 1.00001e-4})
    q = dict(o, **{'time/nlim': 16, 'time/dt_retry': 'true'})
    z = dict(o, **{'time/nlim': 8, 'mesh/nghost': 3, 'mesh/nx2': 16, 'mesh/nx3': 16,
                   'meshblock/nx2': 16, 'meshblock/nx3': 16})
    pairs = [[c.run('shell_sp.athinput', t, k) for t, k in x] for x in (
        (('r_straight', q), ('r_retry1', dict(q, **{'time/dt_retry_force_cycle': 4,
                                                   'time/dt_retry_force_fac': 1.0}))),
        (('mb1', z), ('mb1x2', dict(z, **{'meshblock/nx3': 8}))))]
    restart_pair(c, 'shell_sp.athinput', 16, 8, o)
    for t, d in box.items():
        P, L = {}, floormom(d)
        for f in vett.bins(d, 'hydro_u'):
            H = vett.read_bin(f)
            m = np.array([H['mom%d' % q] for q in (1, 2, 3)]).reshape(3, -1)
            P[H['cycle']] = m.sum(1)/n**3
            s0 = np.abs(m).sum()/n**3
        out['box_' + t] = [float(np.abs(P[q+1] - P[q] - L.get(q, (0, 0))[1]).max()/s0)
                           for q in sorted(P)[:-1]]
        rm.append(max([float(np.abs(v[1]).max()) for q, v in L.items() if q >= 0] or [0]))
    out['box_min'] = min(rm[:3])
    out['exch_ratio'] = max(out.pop('box_exch'))/max(out.pop('box_exch0'))
    for m in ('sp', 'cs'):
        p = []
        for v in (0.0, 0.5):
            d, s = init[m, v], 0.0
            for e, a in vett.read_blocks(vett.bins(d, 'hydro_u')[0]):
                q = [np.linspace(e[2*b], e[2*b+1], a['mom1'].shape[2-b] + 1)
                     for b in range(3)]
                if m == 'sp':
                    om = np.diff(q[2])[:, None]*-np.diff(np.cos(q[1]))[None, :]
                else:
                    X, Y = np.meshgrid(np.tan(0.25*np.pi*q[1]), np.tan(0.25*np.pi*q[2]))
                    om = np.diff(np.diff(np.arctan2(X*Y, np.sqrt(1 + X*X + Y*Y)), axis=0),
                                 axis=1)
                s += (a['mom1']*om[:, :, None]*np.diff(q[0]**3)/3).sum()
            p.append(s)
        out[m + '_init'] = float(abs(p[1] - p[0] - floormom(d)[-1][1][0])/abs(p[0]))
    same = lambda a, b: int(len(a) > 0 and a == b)  # noqa: E731
    a, b = [{k: v[0] for k, v in floormom(os.path.join(c.dir, t)).items() if k >= 8}
            for t in ('straight', 'restarted')]
    out['restart'] = same(a, b)
    for t, x in zip(('retry', 'layout'), pairs):
        out[t] = same(*[{k: v[0] for k, v in floormom(d).items()} for d in x])
    out['warnings'] = warn(*[os.path.join(c.dir, t) for t in os.listdir(c.dir)])
    return out


# the velocity ceiling in the metric: floor_from_ekin keeps u_phi (L_z), cuts the rest

CS_FRAME = {0: ((0, 1, 0), (0, 0, 1), (1, 0, 0)), 1: ((-1, 0, 0), (0, 0, 1), (0, 1, 0)),
            2: ((0, -1, 0), (0, 0, 1), (-1, 0, 0)), 3: ((0, 1, 0), (-1, 0, 0), (0, 0, 1)),
            4: ((1, 0, 0), (0, 0, 1), (0, -1, 0)), 5: ((0, 1, 0), (1, 0, 0), (0, 0, -1))}


def phys_velocity(d, cs):
    """the t = 0 hydro_w velocity of run dir d per cell as Cartesian-frame (V.r_hat,
    V.theta_hat, V.phi_hat): sp the orthonormal components; the cubed sphere the
    contravariant v^a on the panel's unit tangents (cubed_sphere::PanelTangents,
    cubed_sphere::PanelFrame), rebuilt as V = v^1 r_hat + v^2 e_xi + v^3 e_eta"""
    out = []
    for p, (ext, a) in enumerate(vett.read_blocks(vett.bins(d, 'hydro_w')[0])):
        v = np.stack([a['velx'], a['vely'], a['velz']])
        if not cs:
            out.append(v.reshape(3, -1))
            continue
        n3, n2, _ = a['velx'].shape
        c = [ext[2*m] + (np.arange(n) + 0.5)*(ext[2*m + 1] - ext[2*m])/n
             for m, n in ((1, n2), (2, n3))]
        x, y = np.meshgrid(np.tan(0.25*np.pi*c[0]), np.tan(0.25*np.pi*c[1]))
        fa, fb, fn = [np.array(f, float)[:, None, None] for f in CS_FRAME[p]]
        dl = np.sqrt(1 + x*x + y*y)
        q = (fa*x + fb*y + fn)/dl
        e1 = (fa*dl - q*x)/np.sqrt(1 + y*y)
        e2 = (fb*dl - q*y)/np.sqrt(1 + x*x)
        e1, e2 = e1/np.linalg.norm(e1, axis=0), e2/np.linalg.norm(e2, axis=0)
        ph = np.stack([-q[1], q[0], 0*q[0]])/np.hypot(q[0], q[1])
        th = np.cross(ph, q, axis=0)
        V = v[0]*q[..., None] + v[1]*e1[..., None] + v[2]*e2[..., None]
        out.append(np.stack([(V*b[..., None]).sum(0)
                   for b in (q, th, ph)]).reshape(3, -1))
    return np.concatenate(out, 1)


def t_dfl_cs_mhd(c):
    """dfloor_flux_limit on the cubed sphere under <mhd> without a field against <hydro>
    (first-order LLF in both, the same Riemann fluxes): a tilted rigid rotation of cold
    gas 1e-3 above the density floor, so the outflows are cut on all panels, edges and
    corners, one cycle, 32^2 cells per panel.  dm: rms difference of the lateral momenta
    over the largest one (a normal speed u^n for the face's s u^n: 3.0e-4, and it does not
    converge away); dmB: the same for the limiter's part of the momenta (limited -
    unlimited, one cycle of fixed dt) with an azimuthal field, v_A up to 2 sound speeds,
    against <hydro>; cs_*: mhd_budgets of it with HLLD and 16^2 cells per panel (E, M,
    L_z: both panels of a seam take the same momentum off; MeshBlocks, ranks, restart,
    retry)."""
    o = {'rsolver': 'llf', 'fofc': 'false', 'dfloor': 0.999, 'reconstruct': 'dc'}
    p = {'mesh/nx2': 32, 'mesh/nx3': 32, 'meshblock/nx2': 32, 'meshblock/nx3': 32,
         'problem/gas_vr': 0.0, 'problem/rho_lat_amp': 0.0, 'problem/gas_temp': 1e-3,
         'problem/gas_rot_axis': '1.0,2.0,3.0', 'rad_vet/ray_lc_leaves': 0}
    deck = os.path.join(c.dir, 'mhd.athinput')
    with open(os.path.join(DECKS, 'shell_cs.athinput')) as f, open(deck, 'w') as g:
        g.write(f.read().replace('<hydro>', '<mhd>').replace('hydro_u', 'mhd_u_bcc'))
    S = []
    for dk, b in (('shell_cs.athinput', 'hydro'), (deck, 'mhd')):
        k = dict(p, **{b + '/' + q: v for q, v in o.items()})
        S.append((dk, b, dict(k, **{'time/nlim': 1}), {}))
        kb = dict(k, **{'time/tlim': 0.014, b + '/dfloor_keep_velocity': 'false',
                        'problem/b_azi': 0.03, 'problem/b_azi_axis': '2.0,-1.0,1.0'})
        S += [(dk, b + '_lim_' + v, dict(kb, **{b + '/dfloor_flux_limit': v}), {})
              for v in ('true', 'false')]
    q = ('mom2', 'mom3')
    kb.update({'mesh/nx2': 16, 'mesh/nx3': 16, 'meshblock/nx2': 16, 'meshblock/nx3': 16,
               'time/nlim': 8, 'time/tlim': 1e30, 'mhd/rsolver': 'hlld',
               'rad_vet/ray_lc_leaves': 2,    # (1 against 2 ranks)
               'output4/file_type': 'bin', 'output4/variable': 'mhd_divb',
               'output4/bin_double': 'true', 'output4/dt': 1e30})
    out, d = mhd_budgets(c, [(deck, 'cs', kb)], S)
    u = [vett.last_bin(x, w) for x, w in zip(d, ['hydro_u']*3 + ['mhd_u_bcc']*3)]
    x = np.array([[w[v] for v in q] for w in u])/np.abs(u[0]['mom2']).max()
    return dict(dm=float(np.sqrt(((x[3] - x[0])**2).mean())),
                dmB=float(np.sqrt(((x[4] - x[5] - x[1] + x[2])**2).mean())),
                **out)


def t_ceiling_metric(c):
    """the rotating shells (gas_rot 0.3 about z, gas_vr 0.2) with hydro/eos = general,
    floor_from_ekin and vceil = 0.5, below |v| in most cells, against the same run without
    the ceiling, cell by cell at t = 0 (after the initial inversion): u_phi kept (L_z),
    the rest scaled along itself (theta part stays 0), |V| (cs: the metric norm of the
    contravariant v^a) = max(vceil, |v_phi|) where the ceiling acts and unchanged
    elsewhere.  A ceiling on Sum v_a^2 of mixed components, or a split along the wrong
    (co- / contravariant) phi component, fails it on the cubed sphere"""
    vc = 0.5
    o = {'hydro/eos': 'general', 'units/length_cgs': 1.0, 'units/mass_cgs': 1.0,
         'units/time_cgs': 1.0, 'hydro/floor_from_ekin': 'true', 'output2/variable':
         'hydro_w', 'time/nlim': 1, 'problem/gas_rho': 1.0, 'problem/gas_temp': 0.5,
         'problem/e_out': 1.0, 'problem/r0': 2.0, 'problem/width': 0.3,
         'problem/gas_rot': 0.3, 'problem/gas_vr': 0.2, 'problem/rho_lat_amp': 0.0,
         'problem/lat_amp': 0.0, 'mesh/x1max': 3.0}
    out = {}
    d = c.runs([('shell_%s.athinput' % m, m + t, dict(o, **{'hydro/vceil': v}), {})
                for m in ('sp', 'cs') for t, v in (('_free', 0.0), ('_ceil', vc))])
    for m, *q in (('sp', *d[:2]), ('cs', *d[2:])):
        a, b = [phys_velocity(x, m == 'cs') for x in q]
        va, vb = np.linalg.norm(a, axis=0), np.linalg.norm(b, axis=0)
        cap = np.where(va > vc, np.maximum(vc, np.abs(a[2])), va)
        rad = np.abs(a[0]) > 1e-8*va.max()   # (the radial part's scale, where it has one)
        sr = b[0][rad]/a[0][rad]
        out.update({m + '_dvphi': float(np.abs(b[2] - a[2]).max()/va.max()),
                    m + '_dcap': float(np.abs(vb - cap).max()/va.max()),
                    m + '_vtheta': float(np.abs(b[1]).max()/va.max()),
                    m + '_scale_ok': int(np.all((sr >= -1e-13) & (sr <= 1 + 1e-13))),
                    m + '_capped': int((va > vc).sum())})
    return out


def t_mhd_floors(c):
    """the floors of <hydro> under <mhd> (one inversion for both, E less |B|^2/2):
    ceiling_metric as it is, without a field; floor_pay with one (shells: azimuthal,
    beta = 800 where it is strongest; at beta = 8 the gas hardly meets the floor;
    box: oblique): the same budgets, E now with the magnetic energy.  A floor whose payment
    leaves out the field's energy shows in dE; a floor that takes it out of the gas does
    not (the light gets it), but in given."""
    c.field = {}
    out = t_ceiling_metric(c)
    c.field = {'shell_sp.athinput': {'problem/b_azi': 0.005},
               'wave_cart.athinput': {'problem/vet_b0_1': 0.05, 'problem/vet_b0_2': 0.05}}
    out.update(t_floor_pay(c))
    return out


# ---------------------------------------------------------------------------------------
# a non-finite iterate is rejected, never floored

def t_inf_reject(c):
    """the closed shell with rad_vet/dbg_inf = 4: the first stage-1 write-back of
    cycle 4 gives one cell a non-finite E iterate.  The E floor must not raise it
    (no booking of a non-finite raise: nonfinite = implicit_pos_floor creation warnings
    that print inf or nan); the write-back's check rejects the stage, which is redone
    (rejected >= 1), and the run stays energy-exact (dE as conservation_sp)."""
    d = c.run('shell_sp.athinput', 'run', {
        'time/nlim': 8, 'rad_vet/dbg_inf': 4})
    log = open(os.path.join(d, 'run.log')).read()
    cw = [ln for ln in log.splitlines() if 'CLEAN WARNING' in ln]
    out = am_budget(d, 'sp')
    fl = [ln for ln in cw if 'implicit_pos_floor created' in ln]
    return dict(dE=out['dE'], nonfinite=sum(bool(re.search(r'\b(inf|nan)\b', ln,
                                                           re.I)) for ln in fl),
                rejected=sum(('stage fallback' in ln) or ('dt_retry' in ln) for ln in cw))


def t_stall_retry(c):
    """the trapped radiation-acoustic wave of order_stiff in gas that keeps its density (32
    cells, optical depth 1e2 c/c_eq a cell), two steps asked for of 4 crossing times of a
    cell, and twenty of 8 (_long): the passes, which take the gas velocity of the pass
    before, diverge there.  Such a solve must not pass for settled when the stall switch
    drops the gas Newton slope (a pass then moves E by 1e-7 of its error): xt = the largest
    write-back closure |dE + de + dK + h div Phi| over the energies of the solves that were
    kept (.44 when they were; long run .25 when their velocity, which rests with E, was
    judged by its change alone), stalls and retries >= 1.  It measures what the tolerance
    leaves, so it names newton_conv_max = 1e-9, not the default 1e-8."""
    cl, n = 1.0e3, 32
    ceq = vett.radwave_root(1.0, 1.0, cl)[3]
    kap = 100.0*cl*n/ceq
    ar, eig = vett.radwave_root(1.0, kap, cl)[1:3]
    o = {'mesh/nx1': n, 'meshblock/nx1': n, 'time/cfl_number': 1.0e6, 'time/tlim': 1.0e30,
         'time/evolution': 'kinematic', 'time/kinematic_momentum': 'hold',
         'hydro/rsolver': 'advect', 'rad_vet/c_light': cl,
         'rad_vet/arad': ar, 'rad_vet/implicit_cfl': -1.0, 'rad_vet/verbose': 1,
         'rad_vet/newton_conv_max': 1.0e-9, 'problem/radwave_amp': 0.1}
    o.update({'rad_vet/kappa_' + s: kap for s in 'pef'})
    o.update({'problem/' + k: v for k, v in eig.items()})
    out = {}
    for tag, cr, nl in (('', 4.0, 2), ('_long', 8.0, 20)):
        d = c.run('wave_cart.athinput', 'run' + tag,
                  dict(o, **{'time/nlim': nl, 'time/dt_fixed': cr/(n*ceq)}))
        xt, stalls, retries = [], 0, 0
        for ln in open(os.path.join(d, 'run.log')):
            if 'write-back closure' in ln and 'XT' in ln:
                xt.append(float(ln.split()[-1]))
            elif 'DT_RETRY cycle=' in ln or 'stage solve failed' in ln:
                xt.pop()   # (this attempt's last solve was thrown away)
            stalls += 'CLEAN GNSW' in ln
            retries += 'DT_RETRY cycle=' in ln
        out.update({'stalls' + tag: stalls, 'retries' + tag: retries, 'xt' + tag: max(xt),
                    'solves' + tag: len(xt)})
    return out


def t_fast_end(c):
    """thin shell at rest around strong light (depth 2 a cell, E up to 1e3 rho c^2), one step
    of .012: it ends with gas at |v|/c = .519, which no solve inside it sees.  The rays'
    O(v/c) source ends at 1/2: the step must be judged before it is accepted and taken again
    with a smaller dt (cuts >= 1, reason gas_speed; the run stopped in HrTdAccept, where
    nothing can be taken again), and then ends below 1/2 (beta)."""
    d = c.run('shell_sp.athinput', 'run', {
        'time/nlim': 1, 'time/dt_fixed': 0.012, 'time/cfl_number': 1.0e6,
        'time/evolution': 'kinematic', 'time/kinematic_momentum': 'hold',
        'hydro/rsolver': 'advect', 'problem/gas_rot': 0, 'problem/gas_rho': 1.0,
        'problem/gas_temp': 1.0e-3, 'problem/lat_amp': 0.0, 'problem/e_amp': 1.0e5,
        'problem/e_out': 1.0e2, 'rad_vet/implicit_ebath_x1max': 1.0e2, 'rad_vet/kappa_s': 16,
        'rad_vet/implicit_cfl': -1.0})
    h, log = vett.last_bin(d, 'hydro_u'), open(os.path.join(d, 'run.log')).read()
    v = np.sqrt(h['mom1']**2 + h['mom2']**2 + h['mom3']**2)/h['dens']/10.0
    return dict(cuts=len(re.findall('DT_RETRY cycle=.*reason=gas_speed', log)),
                beta=float(v.max()), finite=bool(np.isfinite(v).all()))


def t_cmdline_keys(c):
    """a fresh run's command line names keys its deck does not: one that the code reads is
    taken (a NOTE; its value is used: the hst rows equal those of the deck that names it),
    a misspelt one stops the run (code 1) after the first cycle, as does a block that does
    not exist"""
    o = {'time/nlim': 2}
    a = c.run('shell_sp.athinput', 'deck', dict(o, **{'rad_vet/newton_maxit': 150}))
    b = c.run('shell_sp.athinput', 'cmd', o, args=['rad_vet/newton_maxit=150'])
    out = dict(same=vett.compare_dirs(a, b)[1],
               note=open(os.path.join(b, 'run.log')).read().count('added from the '
                                                                  'command'))
    for t, k in (('typo', 'rad_vet/solver_mg_level=1'), ('block', 'rad_vett/x=1')):
        d = os.path.join(c.dir, t)
        os.makedirs(d, exist_ok=True)
        vett.make_deck(os.path.join(DECKS, 'shell_sp.athinput'),
                       os.path.join(d, 'in.athinput'), o)
        out[t] = vett.run(c.exe, d, ['-i', 'in.athinput', k], threads=c.threads)[0]
    return out


def t_key_fatal(c):
    """keys the code would ignore stop the run: <hydro>/reconstruct other than plm on
    spherical polar (every sweep takes the grid PLM), the same under <mhd> and with
    wb_dirs = all, ix2_bc = polar without use_polar_boundary, the key off spherical polar,
    wb_rho without wellbalance_dynamic, <mhd>/fofc_rsolver = hlle without fofc,
    polar_emf_diss without a polar boundary, dt_retry_views = all on the cubed sphere,
    face_donor_both without face_surface, a removed key named (closure_one = early; 3-D
    spherical polar, open top); a removed key named, even at the value the one
    scheme runs (rm_closure: face_closure = trunk, rm_average: face_average = depth), or
    at another value than the one it runs (rm_lz: lz_return = star).
    The accepted value runs (same: reconstruct = plm named vs not named, hst and
    dumps)."""
    o = {'time/nlim': 2}
    out = dict(same=vett.compare_dirs(c.run('shell_sp.athinput', 'plain', o), c.run(
        'shell_sp.athinput', 'plm', dict(o, **{'hydro/reconstruct': 'plm'})))[1])
    for t, deck, k, msg in (
            ('sp_ppm4', 'shell_sp', {'hydro/reconstruct': 'ppm4'}, 'spherical-polar'),
            ('mhd_wenoz', 'mhd_noise', dict(MHD_SP, **{'mhd/reconstruct': 'wenoz'}),
             'spherical-polar'),
            ('polar', 'shell_sp', {'mesh/ix2_bc': 'polar'}, 'use_polar_boundary'),
            ('polar_cart', 'wave_cart', {'mesh/use_polar_boundary': 'true'},
             'use_polar_boundary'),
            ('wb_all_ppm4', 'mhd_rhse_ct', {
                'mhd/wellbalance_static': 'false', 'mhd/wellbalance_static_reconst':
                'false', 'mhd/wellbalance_dynamic': 'true', 'mhd/wb_x1': 'true',
                'mhd/wb_dirs': 'all', 'mhd/wb_option': 'isothermal',
                'mhd/reconstruct': 'ppm4'}, 'wb_dirs = all'),
            ('wb_rho', 'shell_sp', {'hydro/wb_rho': 'true'}, 'wellbalance_dynamic'),
            ('fofc_hlle', 'mhd_noise', {'mhd/fofc': 'false', 'mhd/fofc_rsolver': 'hlle'},
             'fofc_rsolver'),
            ('rm_average', 'shell_sp', {'rad_vet/face_average': 'depth'},
             'the key was removed'),
            ('rm_closure', 'shell_cs', {'rad_vet/face_closure': 'trunk'},
             'the key was removed'),
            ('donor_alone', 'shell_sp', {'rad_vet/face_donor_both': 'true'},
             'face_donor_both'),
            ('rm_one', 'bath_uniform', {'rad_vet/closure_one': 'early'},
             'the key was removed'),
            ('emf_diss', 'mhd_noise', {'mhd/polar_emf_diss': 'true'}, 'polar_emf_diss'),
            ('views_cs', 'shell_cs', {'rad_vet/advect_face': 'mean',
                                      'time/dt_retry': 'true',
                                      'time/dt_retry_views': 'all'}, 'dt_retry_views'),
            ('rm_lz', 'shell_sp', {'rad_vet/lz_return': 'star'},
             'the key was removed')):
        out[t] = 0
        try:
            c.run(deck + '.athinput', t, dict(o, **k), wait=True)
        except RuntimeError:
            log = open(os.path.join(c.dir, t, 'run.log')).read()
            out[t] = int('FATAL' in log and msg in log)
    return out


def t_restart_keys(c):
    """a restart with a -i deck that does not name a key the file stores with a value
    other than the code default (rad_vet/solver_tol = 5e-11, default 1e-10): one CLEAN
    WARNING line with key, stored value and default (line); the deck naming it: no line
    (named); the run is that of the restart without a deck (same: dumps and hst).  A
    removed key stored in the file (clean_retry_budget = 0, as files of older codes store
    it) stops the run (rm_stored), also with a deck naming it (rm_fatal): restart files of
    older codes are not supported."""
    o = {'time/nlim': 4, 'rad_vet/solver_tol': 5e-11, 'output9/file_type': 'rst',
         'output9/dcycle': 4}
    rst = os.path.abspath(sorted(vett.glob_rst(c.run('shell_sp.athinput', 'w', o)))[-1])
    go = {'time/nlim': 8, 'output9/dcycle': 100000}
    out = {}
    for t, k in (('plain', {}), ('named', {'rad_vet/solver_tol': 5e-11})):
        p = os.path.join(c.dir, t + '.athinput')
        vett.make_deck(os.path.join(DECKS, 'shell_sp.athinput'), p, k)
        d = c.run('shell_sp.athinput', t, go, restart=rst, args=['-i', p])
        out[t] = open(os.path.join(d, 'run.log')).read().count(
            'CLEAN WARNING restart: rad_vet/solver_tol = 5e-11 from the restart file '
            '(code default 1e-10')
    out['line'] = out.pop('plain')
    nd = c.run('shell_sp.athinput', 'nodeck', go, restart=rst)
    out['same'] = vett.compare_dirs(nd, os.path.join(c.dir, 'plain'), last_only=True)[1]
    # a removed key stored in the file (as files of older codes store clean_retry_budget):
    # FATAL, also with a deck naming it
    old = rst[:-4] + '_rmkey.rst'
    b = open(rst, 'rb').read()
    i = b.index(b'<rad_vet>')
    i = b.index(b'\n', i) + 1
    open(old, 'wb').write(b[:i] + b'clean_retry_budget = 0  # Default value added at run '
                          b'time\n' + b[i:])
    try:
        c.run('shell_sp.athinput', 'rm_stored', go, restart=old, wait=True)
        out['rm_stored'] = 0
    except RuntimeError:
        out['rm_stored'] = int('the key was removed' in open(os.path.join(
            c.dir, 'rm_stored', 'run.log')).read())
    p = os.path.join(c.dir, 'rm_false.athinput')
    vett.make_deck(os.path.join(DECKS, 'shell_sp.athinput'), p,
                   {'rad_vet/clean_retry_budget': 'false'})
    try:
        c.run('shell_sp.athinput', 'rm_fatal', go, restart=old, args=['-i', p], wait=True)
        out['rm_fatal'] = 0
    except RuntimeError:
        out['rm_fatal'] = int('the key was removed' in open(os.path.join(
            c.dir, 'rm_fatal', 'run.log')).read())
    return out


# ---------------------------------------------------------------------------------------
# linear momentum: a report, not a pass / fail criterion

def t_momentum_box(c):
    """periodic 3-D Cartesian box (8^3, the radwave along the xyz diagonal, amplitude
    1e-3, 8 cycles): total linear momentum = gas (hydro_u, cell sums) + radiation (the
    face momenta F_f / c^2 of the vet_face dump; each cell's left faces = every face once
    in a periodic box), every cycle.  dP_cyc: per cycle, the largest component of |P -
    P_0| / sum |p_gas| at t = 0.  The scheme does not conserve P in general (see README):
    the numbers are reported; the test passes when the run completes with finite numbers
    and no CLEAN WARNING."""
    n, cl = 8, 10.0
    o = {'mesh/nghost': 3, 'mesh/nx1': n, 'mesh/nx2': n, 'mesh/nx3': n,
         'meshblock/nx1': n, 'meshblock/nx2': n, 'meshblock/nx3': n, 'mesh/x3max': 1.0,
         'mesh/layout_invariant_mode': 'tile', 'mesh/layout_tile': 8,
         'time/tlim': 1e30, 'time/nlim': 8, 'problem/radwave_dir': 'xyz',
         'problem/radwave_amp': 1e-3, 'problem/radwave_eig': 'false',
         'output1/variable': 'vet_face', 'output1/dcycle': 1,
         'output2/variable': 'hydro_u', 'output2/dcycle': 1}
    d = c.run('wave_cart.athinput', 'run', o)
    dv = 1.0/n**3
    P, s0 = {}, None   # by cycle (the final dump repeats the last cycle)
    for fa, fh in vett.pairs(vett.bins(d, 'vet_face'), vett.bins(d, 'hydro_u')):
        A, H = vett.read_bin(fa), vett.read_bin(fh)
        pr = np.array([A['vet_fx%d' % k].sum() for k in (1, 2, 3)])*dv/cl**2
        pg = np.array([H['mom%d' % k].sum() for k in (1, 2, 3)])*dv
        if s0 is None:
            s0 = sum(np.abs(H['mom%d' % k]).sum() for k in (1, 2, 3))*dv
        P[A['cycle']] = pg + pr
    P = [P[k] for k in sorted(P)]
    dp = [float(np.abs(p - P[0]).max()/s0) for p in P[1:]]
    if len(dp) != o['time/nlim'] or not np.all(np.isfinite(dp)):
        raise RuntimeError('momentum_box: %d cycles read, dP %s' % (len(dp), dp))
    w = warn(d)
    return dict(dP_max=max(dp), dP_cyc=dp, warnings=w)


def pledger(d):
    """the CLEAN PLEDGER lines of run dir d: [{class: array, 'dt': dt}] by cycle"""
    out = []
    for t in re.findall(r'CLEAN PLEDGER cycle \d+ (.*)',
                        open(os.path.join(d, 'run.log')).read()):
        w = t.split()
        r, k = {}, None
        for x in w:
            if re.match(r'[a-zA-Z]', x) and x not in ('nan', 'inf'):
                k = x
                r[k] = []
            else:
                r[k].append(float(x))
        out.append({k: np.array(v) for k, v in r.items()})
    return out


def t_p_ledger(c):
    """<hydro>/p_ledger, the momentum ledger (CLEAN PLEDGER, user.hst Pr_*): per accepted
    step END = P(t + dt) - P(t) + hflx dt - (the other books) dt over the gross sum V |p|
    (gas + radiation; Cartesian P on the periodic 8^3 box of radwaves along xyz, the
    radial P on the closed shells), and each book's |x| dt / gross.  The classes that are
    no physical source, flr, mrg, gap (and ntel off the cubed sphere's seams), are
    round-off on every mesh; on the periodic box rad is too (no wall, no geometric term):
    box_small (amplitude 1e-3) and box_violent (0.1, where the cone cut and fwb act).  The
    cone cut and the fwb residual are booked, not exact: cut, fwb > 0 where they act (the
    violent box, shell_sp).
    bitwise: the dumps and the old history columns of shell_sp with the ledger against the
    run without it (0: the ledger only reads); restart_lines: the CLEAN PLEDGER lines of
    shell_sp restarted after 4 cycles that differ from the straight run's (0), restart_hst
    its dumps and every history row against the straight run's (0).
    p_ledger_lz (shell_sp): CLEAN LZLEDGER's |END| over the sum of its |books| (lz_end),
    the LzL_* columns (lz_cols), its dumps and old columns against the run without it
    (lz_bitwise 0), its restarted lines (lz_restart_lines 0) and, with eddington, its
    restarted dumps and history rows (lz_restart_hst 0)."""
    n = 8
    box = {'mesh/nghost': 3, 'mesh/nx1': n, 'mesh/nx2': n, 'mesh/nx3': n,
           'meshblock/nx1': n, 'meshblock/nx2': n, 'meshblock/nx3': n, 'mesh/x3max': 1.0,
           'mesh/layout_invariant_mode': 'tile', 'mesh/layout_tile': 8, 'time/tlim': 1e30,
           'time/nlim': 8, 'problem/radwave_dir': 'xyz', 'problem/radwave_eig': 'false',
           'hydro/p_ledger': 'true', 'output1/dcycle': 1000000,
           'output2/dcycle': 1000000}
    out, w = {}, 0
    rel = lambda L, k: max(  # noqa: E731
        float(vett.absdiff(r[k]*r['dt'][0]/r['gross'][0], 0.0).max()) for r in L)
    runs = [(t, 'wave_cart.athinput', dict(box, **{'problem/radwave_amp': a}))
            for t, a in (('box_small', 1e-3), ('box_violent', 0.1))]
    runs += [(g, 'shell_%s.athinput' % g, {'time/nlim': n, 'hydro/p_ledger': 'true'})
             for g in ('sp', 'cs')]
    ds = [c.run(deck, t, o) for t, deck, o in runs]
    b = c.run('shell_sp.athinput', 'sp_off', {'time/nlim': n})
    lz = c.run('shell_sp.athinput', 'sp_lz', {'time/nlim': n, 'hydro/p_ledger_lz': 'true'})
    # (4 + 4 against 8: the lines)
    subs = []
    for t, k in (('rst', 'p_ledger'), ('rst_lz', 'p_ledger_lz')):
        subs.append(copy.copy(c))
        subs[-1].dir = os.path.join(c.top, t)
        os.makedirs(subs[-1].dir, exist_ok=True)
        subs.append(restart_pair(subs[-1], 'shell_sp.athinput', n, n//2,
                                 {'hydro/' + k: 'true'}))
    sub, rp, subz, rz = subs
    for (t, _, _), d in zip(runs, ds):
        L = pledger(d)
        out[t + '_end'] = rel(L, 'END')
        for k in ('ntel', 'src', 'rad', 'cut', 'fwb', 'flr', 'mrg', 'gap'):
            out['%s_%s' % (t, k)] = rel(L, k)
        out[t + '_ncyc'] = len(L)
        w += warn(d)
    a = ds[2]
    mx = max(vett._bin_diff(fa, fb)[0]
             for fa, fb in vett.pairs(vett.bins(a), vett.bins(b)))
    (la, ha), (lb, hb) = vett.read_hst(vett.hsts(a)[-1]), vett.read_hst(vett.hsts(b)[-1])
    mx = max(mx, float(vett.absdiff(ha[:, :len(lb)], hb).max()) if la[:len(lb)] == lb
             else np.inf)
    out['hst_cols'] = int('Pr_tot' in la and 'Pr_gap' in la)
    out['bitwise'] = mx
    lg = open(os.path.join(lz, 'run.log')).read()
    zl = [[float(v) for v in re.findall(r' ([-+0-9.e]+|-?nan|-?inf)(?= |$)', ' ' + s)]
          for s in re.findall(r'CLEAN LZLEDGER cycle \d+ dt (.*)', lg)]
    # (dt, the books, Lz, END: END over sum |books| + |Lz|/dt)
    out['lz_end'] = max(float(vett.absdiff(abs(z[-1])/max(
        sum(abs(v) for v in z[1:-2]) + abs(z[-2])/z[0], 1e-300), 0.0)) for z in zl)
    w += vett.warnings(lg)
    lzh, lzd = vett.read_hst(vett.hsts(lz)[-1])
    out['lz_cols'] = int('LzL_rbt' in lzh and 'Pr_tot' not in lzh)
    mz = float(vett.absdiff(lzd[:, :len(lb)], hb).max()
               ) if lzh[:len(lb)] == lb else np.inf
    mz = max([mz] + [vett._bin_diff(fa, fb)[0]
                     for fa, fb in vett.pairs(vett.bins(lz), vett.bins(b))])
    out['lz_bitwise'] = mz
    out['restart_hst'] = pool.settle(rp['maxdiff'])
    pl = lambda d: re.findall(  # noqa: E731
        r'CLEAN PLEDGER cycle (\d+) (.*)',
        open(os.path.join(sub.dir, d, 'run.log')).read())
    st = dict(pl('straight'))
    out['restart_lines'] = sum(st.get(k) != v for k, v in pl('restarted'))
    out['lz_restart_hst'] = pool.settle(rz['maxdiff'])
    pz = lambda d: re.findall(  # noqa: E731
        r'CLEAN LZLEDGER cycle (\d+) (.*)',
        open(os.path.join(subz.dir, d, 'run.log')).read())
    sz = dict(pz('straight'))
    out['lz_restart_lines'] = sum(sz.get(k) != v for k, v in pz('restarted')) + (not sz)
    out['warnings'] = w
    return out


# open-x1, theta-periodic shells: the conservation books of the local-frame rays
# (ray_jiang_lean refuses the closed shells' reflecting x1 and theta mirrors)
LEAN_SHELL = {'mesh/ix1_bc': 'outflow', 'mesh/ox1_bc': 'outflow',
              'mesh/ix2_bc': 'periodic', 'mesh/ox2_bc': 'periodic',
              'rad_vet/implicit_bc_x1min': 'marshak', 'rad_vet/implicit_bc_x1max': 'marshak',
              'rad_vet/implicit_ebath_x1min': 4.5399929762484854e-05}
LEAN_FULL = dict(LEAN_SHELL, **{'mesh/ix2_bc': 'polar', 'mesh/ox2_bc': 'polar',
                                'mesh/use_polar_boundary': 'true',
                                'mesh/x2min': 0.0, 'mesh/x2max': np.pi, 'mesh/nx2': 16,
                                'meshblock/nx2': 16, 'mesh/x3max': 2*np.pi, 'mesh/nx3': 16,
                                'meshblock/nx3': 8})


def t_conservation_lean(c):
    """shell_sp's rotating gas and radiation pulse on an open-x1, theta-periodic wedge
    (and, _full, the whole sphere with poles), the run's own ray scheme (with no ray
    keys: ray_jiang_lean on 3-D spherical polar): per accepted step the radial momentum
    ledger (CLEAN PLEDGER: END = P(t+dt) - P(t) - the books, boundary faces' hflx and
    rad_bnd booked) over the gross sum V |p| (p_end), its rad book (the radiation's
    write-back residual, p_rad), and the L_z ledger (CLEAN LZLEDGER, the radiation's
    boundary torque rbt and the gas's hflx booked: END over the sum of its books, lz_end);
    gas + radiation energy and mass drifts of the history (dE, dM: open faces, so these
    include the boundary fluxes, reported); fvc_E: the ray_fvc walk's energy books on a
    Cartesian box (radiation waves, open x2 walls) at round-off"""
    out, w = {}, 0
    n = 8
    for tag, geo in (('', LEAN_SHELL), ('_full', LEAN_FULL)):
        d = c.run('shell_sp.athinput', 'p' + tag, dict(geo, **{
            'time/nlim': n, 'hydro/p_ledger': 'true'}))
        L = pledger(d)
        rel = lambda k: max(  # noqa: E731
            float(vett.absdiff(r[k]*r['dt'][0]/r['gross'][0], 0.0).max()) for r in L)
        out['p_end' + tag], out['p_rad' + tag] = rel('END'), rel('rad')
        out['p_ncyc' + tag] = len(L)
        w += warn(d)
        z = c.run('shell_sp.athinput', 'lz' + tag, dict(geo, **{
            'time/nlim': n, 'hydro/p_ledger_lz': 'true'}))
        lg = open(os.path.join(z, 'run.log')).read()
        zl = [[float(v) for v in re.findall(r' ([-+0-9.e]+|-?nan|-?inf)(?= |$)', ' ' + s)]
              for s in re.findall(r'CLEAN LZLEDGER cycle \d+ dt (.*)', lg)]
        out['lz_end' + tag] = max(float(vett.absdiff(abs(q[-1])/max(
            sum(abs(v) for v in q[1:-2]) + abs(q[-2])/q[0], 1e-300), 0.0)) for q in zl
                                  ) if zl else float('nan')
        b = am_budget(z, 'sp')
        out['dE' + tag], out['dM' + tag] = b['dE'], b['dM']
        w += vett.warnings(lg)
    # ray_fvc (the Cartesian exact-crossing walk, its booked face sums in the E rows, the
    # E rows' memory E^n): radiation waves of 10 % along xyz in a 16^3
    # box with open x2 walls (ray_foot's box), the HRFLUX books' energy per solve
    # (d sum V (E + gas energy) + the outflow, over the sums of magnitudes): fvc_E
    box = {'mesh/nghost': 3, 'mesh/nx1': 16, 'mesh/nx2': 16, 'mesh/nx3': 16,
           'mesh/x3max': 1.0, 'mesh/layout_tile': 8, 'meshblock/nx1': 16,
           'meshblock/nx2': 8, 'meshblock/nx3': 8, 'time/tlim': 1e30, 'time/nlim': n,
           'problem/radwave_dir': 'xyz', 'problem/radwave_eig': 'false',
           'problem/radwave_amp': 0.1, 'mesh/ix2_bc': 'outflow', 'mesh/ox2_bc': 'outflow',
           'rad_vet/implicit_bc_x2min': 'marshak', 'rad_vet/implicit_bc_x2max': 'marshak',
           'rad_vet/verbose': 1}
    f = c.run('wave_cart.athinput', 'fvc', box)
    lg = open(os.path.join(f, 'run.log')).read()
    e = re.findall(r'HRFLUX books .* res_E (\S+)', lg)
    out['fvc_E'] = float(np.abs(np.array(e, dtype=float)).max()) if e else float('nan')
    out['fvc_nbooks'] = len(e)
    w += warn(f)
    out['warnings'] = w
    return out


# ---------------------------------------------------------------------------------------
# IDORT literature tests (Ma et al. 2025; Jiang 2021): beams, shadow, emitting cylinder
# and radiative shocks against exact or semi-analytic solutions

def beam_list(d):
    """[(E_b, angle deg, x2 lo, x2 hi)] of the implicit_beam keys of run d, with the
    in-plane angle the code snapped each beam to (its log line), which the exact solution
    uses."""
    p = vett.parse_deck_text(open(os.path.join(d, 'in.athinput')).read())['rad_vet']
    ang = dict(re.findall(r'implicit_beam(\d+): .*in-plane ang=(\S+) deg',
                          open(os.path.join(d, 'run.log')).read()))
    return [(float(p['implicit_beam%d_e' % b]), float(ang[str(b)]),
             float(p['implicit_beam%d_y0' % b]), float(p['implicit_beam%d_y1' % b]))
            for b in range(int(p['implicit_beam_n']))]


def mesh_of(d):
    return vett.parse_deck_text(open(os.path.join(d, 'in.athinput')).read())['mesh']


def straight_beams(b, x1, x2, h1, h2, L, ns):
    """cell averages (ns x ns sub-samples) of the beams b (beam_list) in cells of h1 x h2
    at x1 (from their entry on) and x2, of period L"""
    o = (np.arange(ns) + 0.5)/ns - 0.5
    xs, ys = (x1[:, None] + o*h1).ravel(), (x2[:, None] + o*h2).ravel()
    E = np.zeros((len(x2), len(x1)))
    for e, ang, y0, y1 in b:
        y = (ys[:, None] - xs[None, :]*np.tan(np.radians(ang)) - y0) % L
        E += e*(y < y1 - y0).reshape(len(x2), ns, len(x1), ns).mean(axis=(1, 3))
    return E


def beams_exact(d, ns=16):
    """the straight beams of run d entering at x1min, x2 periodic"""
    p, (x1, x2, _) = mesh_of(d), vett.cell_centres(d)
    return straight_beams(beam_list(d), x1 - float(p['x1min']), x2, x1[1] - x1[0],
                          x2[1] - x2[0], float(p['x2max']) - float(p['x2min']), ns)


def l1(a, b):
    return float(np.abs(a - b).sum()/np.abs(b).sum())


def t_idort_beams(c):
    """two crossing beams in vacuum: E against the exact straight beams (L1 over the box;
    lum_top: the energy of the third row below the x1max face relative to the exact row
    sum);
    flux_err: the largest |x1 energy flux through a row (sum of vet_phi1) / injected - 1|;
    F_nocone: the largest |F|/(c E_max)"""
    d = c.run('idort_beams.athinput', 'run')
    m, Ex = vett.last_bin(d, 'vet'), beams_exact(d)
    E, x2 = m['vet_e'][0], vett.cell_centres(d)[1]
    cl = float(vett.parse_deck_text(open(os.path.join(d, 'in.athinput')).read())
               ['rad_vet']['c_light'])
    fin = sum(e*np.cos(np.radians(a))*(y1 - y0) for e, a, y0, y1 in beam_list(d))
    fx = m['vet_phi1'][0].sum(axis=0)*(x2[1] - x2[0])/cl
    # lum_top: against the exact row sum, sum_b E_b (y1 - y0)/dx2 (a column's sum of
    # exact cell means of straight beams, any angle; beams_exact's sub-samples sit on
    # the 45 deg beam edges and undercount it by 0.8 %)
    row = sum(e*(y1 - y0) for e, _, y0, y1 in beam_list(d))/(x2[1] - x2[0])
    return dict(L1=l1(E, Ex), lum_top=float(E[:, -3].sum()/row),
                flux_err=float(np.abs(fx/fin - 1.0).max()),
                F_nocone=float(max(np.abs(m['vet_f%d' % a]).max() for a in (1, 2)) /
                               (cl*m['vet_e'].max())))


def t_layer_beams(c):
    """the beams through layers of 2:1:2 (all directions; the edges at x1 = -1, 1), which
    they enter 2 coarse cells wide: E of each layer's own cells against the exact straight
    beams (L1), and each x1 row's mean of E and of vet_phi1 against their exact values
    (row_E, row_F: the largest difference; the light that passes an edge is one number)"""
    d = c.run('idort_beams.athinput', 'run', {
        'mesh/layer_f': '2:1:2', 'mesh/layer_f1': '2:1:2', 'mesh/layer_x1': '-1.0:1.0',
        'mesh/layout_tile_x1': 16, 'meshblock/nx1': 16, 'meshblock/nx2': 16})
    m, p, b = vett.last_bin(d, 'vet'), mesh_of(d), beam_list(d)
    cl = float(vett.parse_deck_text(open(os.path.join(d, 'in.athinput')).read())
               ['rad_vet']['c_light'])
    x0, y0, L = 0.0, float(p['x2min']), float(p['x2max']) - float(p['x2min'])
    dx = L/int(p['nx2'])
    row = sum(e*(q1 - q0) for e, _, q0, q1 in b)/L
    fin = cl*sum(e*np.cos(np.radians(a))*(q1 - q0) for e, a, q0, q1 in b)/L
    s = np.zeros(4)
    for r in m['_rows']:
        h, E, F = r['f']*dx, r['vet_e'][0], r['vet_phi1'][0]
        x, y = (np.arange(E.shape[1]) + 0.5)*h, y0 + (np.arange(E.shape[0]) + 0.5)*h
        Ex = straight_beams(b, x0 + x, y, h, h, L, 16)
        x0 += E.shape[1]*h
        s[:2] += np.abs(E - Ex).sum()*h*h, Ex.sum()*h*h
        s[2] = max(s[2], np.abs(E.mean(axis=0)/row - 1.0).max())
        s[3] = max(s[3], np.abs(F.mean(axis=0)/fin - 1.0).max())
    return dict(L1=s[0]/s[1], row_E=s[2], row_F=s[3])


def t_idort_beams_mb(c):
    """the beams on 4 MeshBlocks against 1 MeshBlock: along x2 in tile mode (identical),
    along x1 in block mode with <mesh>/layout_tile_x1 64 in both runs (identical: the
    solve's x1 tiles do not depend on the split).  Four steps, each longer than light's
    way through the box (c dt = 4.7, the box 4), every step compared."""
    n = {'time/nlim': 4, 'output1/dcycle': 1}
    t = dict(n, **{'mesh/layout_invariant_mode': 'tile', 'mesh/layout_tile': 16})
    bl = dict(n, **{'mesh/layout_invariant_mode': 'block', 'mesh/layout_tile_x1': 64})
    a, x2, b, x1 = c.runs([
        ('idort_beams.athinput', 'tile1', t, {}),
        ('idort_beams.athinput', 'tile4x2', dict(t, **{'meshblock/nx2': 16}), {}),
        ('idort_beams.athinput', 'block1', bl, {}),
        ('idort_beams.athinput', 'block4x1', dict(bl, **{'meshblock/nx1': 64}), {})])
    return dict(maxdiff_tile_x2=vett.compare_dirs(a, x2)[1],
                maxdiff_block_x1=vett.compare_dirs(b, x1)[1])


def x1_all(c, tag, deck, one, many, keys, single, ranks, rst=0):
    """x1_blocks_*: with a pool the MeshBlocks along x1 on several ranks, with a restart file
    at step 2, and rst ranks (0: none) that go on from it, against the 1 MeshBlock run
    (geotests.together); without one, or where they differ, single(c)"""
    if 'VETT_POOL' not in os.environ:
        return single(c)
    b = c.run(deck, tag + 'all', dict(many, **{
        'output9/file_type': 'rst', 'output9/dcycle': 2} if rst else {}), ranks=ranks)
    return geotests.together(c, keys, lambda: [(b, one, False)] + ([
        (geotests.go_on(c, b, tag + 'all_rst', 1, rst, 4), one, True)] if rst else []), single)


def cut_shell(d):
    """the shell of run d's last ray cut (0: none)"""
    cuts = re.findall(r'CLEAN ray cut cycle \d+ shell -?\d+ -> (\d+)',
                      open(os.path.join(d, 'run.log')).read())
    return int(cuts[-1]) if cuts else 0


def t_x1_blocks_sp(c):
    """several MeshBlocks along x1 on the spherical-polar shell (the ray sweep level by
    level, ScX1Hand; the reflecting top's remainder handed down), <mesh>/layout_tile_x1
    8: 1, 2 and 4 MeshBlocks along x1 bitwise (maxdiff_x1: the solve's x1 tiles, their
    F-line joins and sums do not depend on the split); 2 along x1 on 1 and 2 ranks
    bitwise (maxdiff_ranks); 4 along x1 straight vs a restart after 2 of 4 cycles
    bitwise (maxdiff_restart); an open top, thick enough for the ray cut, 1 vs 2 and 4
    along x1, 4 on 2 ranks and 4 restarted bitwise (maxdiff_x1_open; ray_cut_shell the
    cut of the 1 MeshBlock run), and again with ray_cut_err = 1e-4 (maxdiff_x1_err,
    ray_cut_shell_err); no CLEAN WARNING.  With a pool each of the three: 4 along x1 on 2
    (err 4) ranks, and a restart on one, at once (x1_all)."""
    o = {'time/nlim': 4, 'mesh/layout_tile': None, 'mesh/layout_tile_x1': 8,
         'meshblock/nx1': 16}
    deck, one, n4 = 'shell_sp.athinput', {'meshblock/nx1': 32}, {'meshblock/nx1': 8}
    a = c.run(deck, 'r1', dict(o, **one))

    def plain(c):
        b, b4 = c.run(deck, 'r2', o), c.run(deck, 'r4', dict(o, **n4))
        return {'maxdiff_ranks': vett.compare_dirs(b, c.run(deck, 'r2_np2', o, ranks=2))[1],
                'maxdiff_x1': max(vett.compare_dirs(a, b)[1], vett.compare_dirs(a, b4)[1]),
                'maxdiff_restart': restart_pair(c, deck, 4, 2, dict(o, **n4))['maxdiff']}
    out = x1_all(c, 'r4_', deck, a, dict(o, **n4), [
        'maxdiff_x1', 'maxdiff_ranks', 'maxdiff_restart'], plain, 2, 1)
    # an open top, scattering enough for the ray cut: 1 vs 2 and 4 MeshBlocks along x1
    # bitwise (maxdiff_x1_open), the cut shell of the 1 MeshBlock run (ray_cut_shell)
    # (tau 1.2 per cell, the gradient test off: the cut 9 cells below the top, across a
    # level boundary on 4 MeshBlocks)
    p = dict(o, **{'rad_vet/implicit_bc_x1max': 'marshak', 'rad_vet/kappa_s': 0.096,
                   'rad_vet/ray_cut_r': 1.0, 'rad_vet/verbose': 1})
    ao, p4 = c.run(deck, 'o1', dict(p, **one)), dict(p, **n4)
    out.update(x1_all(c, 'o4_', deck, ao, p4, ['maxdiff_x1_open'], lambda c: {
        'maxdiff_x1_open': max(*[vett.compare_dirs(ao, c.run(deck, *q[:2], ranks=q[2]))[1]
                                 for q in (('o2', p, 1), ('o4', p4, 1), ('o4_np2', p4, 2))],
                               restart_pair(c, deck, 4, 2, p4)['maxdiff'])}, 2, 1))
    # the same with ray_cut_err = 1e-4 (sums over a shell): 1 MeshBlock vs 4 along
    # x1 and 2 along phi on 4 ranks, straight and restarted (tau 50 per cell: the cut moves
    # with the light, through three MeshBlocks; 8 x 8 tiles)
    e = dict(p, **{'rad_vet/ray_cut_r': None, 'rad_vet/ray_cut_err': 1e-4,
                   'rad_vet/kappa_s': 4.0, 'mesh/nx3': 16, 'meshblock/nx3': 16,
                   'mesh/layout_tile': 8})
    ae, e8 = c.run(deck, 'e1', dict(e, **one)), dict(e, **n4, **{'meshblock/nx3': 8})
    out.update(x1_all(c, 'e8_', deck, ae, e8, ['maxdiff_x1_err'], lambda c: {
        'maxdiff_x1_err': max(vett.compare_dirs(ae, c.run(deck, 'e8_np4', e8, ranks=4))[1],
                              restart_pair(c, deck, 4, 2, e8, sub='err_')['maxdiff'])}, 4, 1))
    out['ray_cut_shell'], out['ray_cut_shell_err'] = cut_shell(ao), cut_shell(ae)
    out['warnings'] = warn(a)
    return out

def t_x1_blocks_cs(c):
    """several MeshBlocks along x1 on the cubed-sphere shell (the lines go on from
    block to block), layout_tile_x1 8: 1
    and 2 MeshBlocks along x1 bitwise (maxdiff_x1); 2 along x1 on 1, 2 and 4 ranks bitwise
    (maxdiff_ranks); restart bitwise (maxdiff_restart); an open top, thick enough for the
    ray cut, 1 vs 2 along x1 and 2 on 4 ranks bitwise (maxdiff_x1_open; ray_cut_shell the
    cut of the 1 MeshBlock run), and with ray_cut_err = 1e-4, 2 on 4 ranks and restarted
    (maxdiff_x1_err, ray_cut_shell_err); a removed key, vet_gd_band_ring = true, stops
    the run and is named (fatal_ring); no CLEAN WARNING.  With a pool each of the three:
    2 along x1 on 4 ranks and a restart on 2 at once (x1_all)."""
    o = {'time/nlim': 4, 'mesh/layout_tile': None, 'mesh/layout_tile_x1': 8,
         'meshblock/nx1': 8}
    deck, one = 'shell_cs.athinput', {'meshblock/nx1': 16}
    a = c.run(deck, 'r1', dict(o, **one))

    def plain(c):
        b = c.run(deck, 'r2', o)
        return {'maxdiff_x1': vett.compare_dirs(a, b)[1],
                'maxdiff_ranks': max(vett.compare_dirs(b, c.run(
                    deck, 'r2_np%d' % n, o, ranks=n))[1] for n in (2, 4)),
                'maxdiff_restart': restart_pair(c, deck, 4, 2, o)['maxdiff']}
    out = x1_all(c, 'r2_', deck, a, o, ['maxdiff_x1', 'maxdiff_ranks', 'maxdiff_restart'],
                 plain, 4, 2)
    # (tau >= 1.6 per cell, the gradient test off: the cut 10 optical depths below the
    # top)
    p = dict(o, **{'rad_vet/implicit_bc_x1max': 'marshak', 'rad_vet/ray_cut_r': 1.0,
                   'rad_vet/verbose': 1})
    ao = c.run(deck, 'o1', dict(p, **one))
    out.update(x1_all(c, 'o2_', deck, ao, p, ['maxdiff_x1_open'], lambda c: {
        'maxdiff_x1_open': max(vett.compare_dirs(ao, c.run(deck, 'o2', p))[1],
                               vett.compare_dirs(ao, c.run(deck, 'o2_np4', p, ranks=4))[1])}, 4))
    # the same with ray_cut_err = 1e-4 (sums over a shell; 10 times the opacity and a tenth
    # of the gas' speed: at the deck's v/c = .03 the limit's error is above 1e-4 everywhere)
    e = dict(p, **{'rad_vet/ray_cut_r': None, 'rad_vet/ray_cut_err': 1e-4,
                   'rad_vet/kappa_s': 200.0, 'problem/gas_rot': 0.03,
                   'problem/gas_vr': 0.02})
    ae = c.run(deck, 'e1', dict(e, **one))
    out.update(x1_all(c, 'e2_', deck, ae, e, ['maxdiff_x1_err'], lambda c: {
        'maxdiff_x1_err': max(vett.compare_dirs(ae, c.run(deck, 'e2_np4', e, ranks=4))[1],
                              restart_pair(c, deck, 4, 2, e, sub='err_')['maxdiff'])}, 4, 2))
    try:
        c.run('shell_cs.athinput', 'ring', dict(o, **{'rad_vet/vet_gd_band_ring': 'true',
                                                      'time/nlim': 1}), wait=True)
        out['fatal_ring'] = 0
    except RuntimeError:
        log = open(os.path.join(c.dir, 'ring', 'run.log')).read()
        out['fatal_ring'] = int('vet_gd_band_ring' in log and 'FATAL' in log)
    out['ray_cut_shell'], out['ray_cut_shell_err'] = cut_shell(ao), cut_shell(ae)
    out['warnings'] = warn(a)
    return out


def t_x1_blocks_cart(c):
    """several MeshBlocks along x1 on a Cartesian mesh, <mesh>/layout_tile_x1: the open
    shadow (140 x 80, 16 x 16 lateral tiles, L 35) on 1, 2, 4 MeshBlocks along x1, 4
    cycles, bitwise (maxdiff_x1); its 2 MeshBlocks on 2 ranks bitwise (maxdiff_ranks); the
    periodic radwave (128 x 4, L 32; the periodic x1 sweep at a fixed vet_x1_npass 16) the
    same (maxdiff_x1_per, maxdiff_ranks_per); an unset layout_tile_x1 with 2 MeshBlocks
    along x1 is FATAL (fatal_unset); no CLEAN WARNING.  With a pool 4 along x1 on 2 ranks
    against 1 at once (x1_all)."""
    out, runs = {}, []
    arms = (('', 'rad_shadow.athinput', 'sh', 140, {'mesh/layout_tile_x1': 35}),
            ('_per', 'wave_cart.athinput', 'rw', 128,
             {'mesh/layout_tile_x1': 32}))
    for tag, deck, nm, n1, ko in arms:
        o = dict({'time/nlim': 4, 'time/tlim': 1e30}, **ko)
        a = c.run(deck, nm + '1', dict(o, **{'meshblock/nx1': n1}))

        def single(c, deck=deck, nm=nm, n1=n1, o=o, a=a, tag=tag):
            r = [c.run(deck, '%s%d' % (nm, k), dict(o, **{'meshblock/nx1': n1//k}))
                 for k in (2, 4)]
            s2 = c.run(deck, nm + '2_np2', dict(o, **{'meshblock/nx1': n1//2}), ranks=2)
            return {'maxdiff_x1' + tag: max(vett.compare_dirs(a, q)[1] for q in r),
                    'maxdiff_ranks' + tag: vett.compare_dirs(r[0], s2)[1]}
        out.update(x1_all(c, nm, deck, a, dict(o, **{'meshblock/nx1': n1//4}), [
            'maxdiff_x1' + tag, 'maxdiff_ranks' + tag], single, 2))
        runs.append(a)
    u = {'time/nlim': 1, 'time/tlim': 1e30, 'meshblock/nx1': 70}
    try:
        c.run('rad_shadow.athinput', 'unset', u, wait=True)
        out['fatal_unset'] = 0
    except RuntimeError:
        log = open(os.path.join(c.dir, 'unset', 'run.log')).read()
        out['fatal_unset'] = int('layout_tile_x1' in log and 'FATAL' in log)
    out['warnings'] = warn(*runs)
    return out


def shadow_exact(d, nsub=4096):
    """E of the beams attenuated along straight rays back to x1min through the ellipse
    rho = rho0 (1 + (ratio - 1)/(1 + exp(delta (r^2 - 1)))), r^2 = (x/ax)^2 + (y/ay)^2,
    rho kappa = rho^2 T^-3.5 = rho^5.5 (T = 1/rho); point values at the cell centres."""
    p, (x1, x2, _) = mesh_of(d), vett.cell_centres(d)
    q = vett.parse_deck_text(open(os.path.join(d, 'in.athinput')).read())['problem']
    ax, ay, dl, r0, rt = (float(q['shadow_' + k])
                          for k in ('ax', 'ay', 'delta', 'rho0', 'ratio'))
    x1a, x2a = float(p['x1min']), float(p['x2min'])
    L, lx = float(p['x2max']) - x2a, float(p['x1max']) - x1a
    E = np.zeros((len(x2), len(x1)))
    for e, ang, _, _ in beam_list(d):
        t = np.tan(np.radians(ang))
        for i, xc in enumerate(x1):
            n = int(np.ceil(nsub*(xc - x1a)/lx)) + 8
            s = x1a + (np.arange(n) + 0.5)*(xc - x1a)/n
            y = (x2[:, None] - (xc - s)*t - x2a) % L + x2a
            z = np.clip(dl*((s/ax)**2 + (y/ay)**2 - 1.0), -700.0, 700.0)
            rho = r0*(1.0 + (rt - 1.0)/(1.0 + np.exp(z)))
            E[:, i] += e*np.exp(-(rho**5.5).sum(axis=1) *
                                (xc - x1a)/n/np.cos(np.radians(ang)))
    return E


def t_idort_shadow(c, deck='idort_shadow.athinput'):
    """two beams past an opaque ellipse: E against the exact attenuated beams (L1)"""
    d = c.run(deck, 'run')
    return dict(L1=l1(vett.last_bin(d, 'vet')['vet_e'][0], shadow_exact(d)))


def t_idort_shadow_gl(c):
    return t_idort_shadow(c, 'idort_shadow_gl.athinput')


def t_idort_cylinder(c):
    """homogeneous emitting cylinder: E, the energy flux (vet_phi1, 2: F_out) and the face
    momentum (vet_f1, 2: FH_out) in 400 cells outside, against the exact light of the test's
    own cells with all periodic neighbours (ref/idort_cylinder_cells.npz,
    make_cylinder_ref.py), relative L1, the fluxes as vectors.  (The round disc's light
    is 1.3 % fainter than that of the cells that make it here:
    perfect light missed it by .020.)  E_in: E in the cells along y = 0 inside, against the
    same exact light averaged over each cell, at most what short characteristics with
    512 directions miss it by.  E_in_old: against the disc's light at the cells' centres
    (ref/idort_cylinder_exact.npz), reported without a limit: the exact averages
    themselves miss that one by .0010.
    THE LINES ARE FINER HERE THAN IN THE STARS: 32 polar angles x 256 azimuths, a setting of
    this test.  The steady light is asked: light is 1e6 times faster here than in the
    deck, so that one step is steady (E to 3e-6 of three steps'), not the 43 of c dt = 30
    cells.  _dflt: the lines ray_lc_ang gives by default (6 x 24, as the stars have them)
    and the deck's 43 steps from the dark, reported without a limit: what so few
    directions miss far from a small body.  old_light: the light those 43 steps end in,
    much of it held over from step to step, against that of one step of the fast light,
    which holds none that counts: E over the box, relative L1."""
    out, z = {}, np.load(os.path.join(HERE, 'ref', 'idort_cylinder_cells.npz'))
    fast = {'rad_vet/c_light': 1.0e8, 'rad_vet/implicit_cfl': 1.0e8, 'time/nlim': 1}
    *runs, d = c.runs([('idort_cylinder.athinput', n, o, {}) for n, o in (
        ('run', dict(fast, **{'rad_vet/ray_lc_nc': 32, 'rad_vet/ray_lc_npsi': 256})),
        ('dflt', {}), ('fast', fast))])
    out['old_light'] = l1(*(vett.last_bin(q, 'vet')['vet_e'][0] for q in (runs[1], d)))
    for tag, d in zip(('', '_dflt'), runs):
        m, (x1, x2, _) = vett.last_bin(d, 'vet'), vett.cell_centres(d)
        cl = float(vett.parse_deck_text(open(os.path.join(d, 'in.athinput')).read())
                   ['rad_vet']['c_light'])
        ex = np.load(os.path.join(HERE, 'ref', 'idort_cylinder_exact.npz'))
        j, s = np.argsort(np.abs(x2))[:2], x1 > 0          # the two rows next to y = 0
        i = ex['x'] < 1.0
        e = m['vet_e'][0][j].mean(axis=0)[s][i]
        out['E_in' + tag], out['E_in_old' + tag] = l1(e, z['Ein']), l1(e, ex['E'][i])
        q = (z['j'], z['i'])
        out['E_out' + tag] = l1(m['vet_e'][0][q], z['E'])
        for k, v in (('F_out', 'vet_phi'), ('FH_out', 'vet_f')):
            e = [m[v + a][0][q]/cl - z['F' + b] for a, b in (('1', 'x'), ('2', 'y'))]
            out[k + tag] = float(np.hypot(*e).sum()/np.hypot(z['Fx'], z['Fy']).sum())
    return out


def dark_told(log):
    """the cells whose own light came out <= 0 in a light into the dark: at most in a build of
    a step's new light (q > 0; also a line that does not say which build), and in a start's
    own; the builds that saw light below half the steady light.  None of these: the log does
    not have these lines (another code, or verbose = 0), and 0 cells means nothing"""
    n = re.findall(r'^RAYLC cycle \d+(?: q (\S+))?: told J <= 0 in (\d+) cells', log, re.M)
    new = [int(x) for q, x in n if not q or float(q) > 0.0]
    old = [int(x) for q, x in n if q and float(q) <= 0.0]
    return (max(new + [0]), max(old + [0]), len(re.findall(
        r'^RAYLC cycle \d+: light below half the steady light at', log, re.M)))


def t_lc_dark(c):
    """a hot opaque cylinder (a T^4 = 1e4) switched on in dark empty gas (E = 1e-12), light's
    way 0.5 in ten steps (rays_td_init = local): where light has not come the lines' light is
    the sum of what arrived.  As the steady light less its lag it is the two's round-off,
    6e-8 of 1e4.  dark: cells whose own light came out <= 0, at the worst build of a step's new
    light (q > 0).  dark_start (no limit): those of the start's own build (q <= 0), 88, all
    surface cells of the body: they give out 2 to 4 % more than their mean chi S, as J' books
    it, and have no light yet to set against it; the first step's light mends it.  seen: the
    builds whose log line tells of light below half the steady one, at least the ten steps'
    (none: the log cannot answer).  retries;
    ahead: the largest E beyond r = 3 (light's way ends at 1.5) over the body's."""
    d = c.run('idort_cylinder.athinput', 'run', {
        'rad_vet/ray_lc_nc': 6, 'rad_vet/ray_lc_npsi': 32, 'rad_vet/rays_td_init': 'local',
        'rad_vet/verbose': 1, 'problem/cyl0_t': 10.0, 'problem/cyl0_rho': 1000.0,
        'time/dt_fixed': 5.0e-4, 'time/tlim': 5.0e-3, 'output1/dt': 5.0e-3})
    log = open(os.path.join(d, 'run.log')).read()
    m, (x1, x2, _) = vett.last_bin(d, 'vet'), vett.cell_centres(d)
    e, r = m['vet_e'][0], np.hypot(*np.meshgrid(x1, x2))
    n = dark_told(log)
    return dict(dark=n[0], dark_start=n[1], seen=n[2],
                retries=len(re.findall(r'^DT_RETRY cycle', log, re.M)),
                ahead=float(e[r > 3.0].max()/1.0e4), least=float(e.min()))


def t_lc_dark_lay(c):
    """lc_dark's cylinder with ten times the step (c dt = 8 cells: stretches of many
    crossings), and other stretches from a restart at cycle 4 on, light on its way into the
    dark, for each number of old light's parts (ray_lc_past 0, 1, 3).  every_*: stretches of
    one crossing (ray_lc_hold = 0), each within an old one, whose kind and straight line it
    takes: the first step after is the same to float round-off (the largest difference of E
    over the largest E).  twice_*: twice as long (ray_lc_hold = 2); some cover old ones that
    hold the light and others that hold its lag: the first step's change of E (L1) over what
    the stretches themselves cost there, the distance of the unchanged run from one with every
    crossing its own.  dark: cells whose own light of a step came out <= 0; seen: the fewest
    builds of a run that tell of light below half the steady one; relaid: runs that laid them
    anew, once each; lost: those that lost the old light; retries"""
    out = dict(dark=0, seen=99, relaid=0, lost=0, retries=0)

    def look(d, n=None):
        t = open(os.path.join(d, 'run.log')).read()
        n = dark_told(t)
        out['dark'] = max(out['dark'], n[0])
        out['seen'] = min(out['seen'], n[2])
        out['relaid'] += (t.count("the light's lag held at") == 1)
        out['lost'] += t.count('no stored light at this step')
        out['retries'] += len(re.findall(r'^DT_RETRY cycle', t, re.M))
        return [v for v in (vett.read_bin(f) for f in vett.bins(d, 'vet'))
                if v['cycle'] == 5][0]['vet_e']
    k = {'rad_vet/ray_lc_nc': 6, 'rad_vet/ray_lc_npsi': 32, 'rad_vet/rays_td_init': 'local',
         'rad_vet/verbose': 1, 'problem/cyl0_t': 10.0, 'problem/cyl0_rho': 1000.0,
         'time/dt_fixed': 5.0e-3, 'time/tlim': 1.0, 'time/nlim': 5, 'output1/dt': 1.0e9,
         'output1/dcycle': 1}
    for p in (0, 1, 3):
        q = dict(k, **{'rad_vet/ray_lc_past': p})
        a = c.run('idort_cylinder.athinput', 'kept_%d' % p, dict(q, **{
            'output9/file_type': 'rst', 'output9/dcycle': 4}))
        E = look(a)
        fine = look(c.run('idort_cylinder.athinput', 'fine_%d' % p,
                          dict(q, **{'rad_vet/ray_lc_hold': 0})))
        for tag, h in (('every', 0), ('twice', 2)):
            w = '%s_%d' % (tag, p)
            d = np.abs(look(c.run('', w, {
                'time/nlim': 6, 'rad_vet/ray_lc_hold': h, 'rad_vet/ray_lc_past': p},
                restart=os.path.relpath(vett.glob_rst(a)[1], os.path.join(c.dir, w)))) - E)
            out[w] = float(d.max()/E.max() if h == 0 else d.sum()/np.abs(E - fine).sum())
        for f in vett.glob_rst(a):
            os.remove(f)
    return out


def t_idort_radshock(c, m, deck='idort_radshock_m%s.athinput'):
    """Lowrie & Edwards radiative shock started from its semi-analytic profile: rho, v,
    T_gas, T_rad at the end against the profile (no shift), L1 / mean |reference|."""
    ref = os.path.join(HERE, 'ref', 'idort_radshock_m%s.txt' % m)
    d = c.run(deck % m, 'run', {'problem/vet_shock_ref': ref})
    p = vett.parse_deck_text(open(os.path.join(d, 'in.athinput')).read())
    tu, ar = float(p['problem']['vet_shock_tunit']), float(p['rad_vet']['arad'])
    h, r = vett.last_bin(d, 'hydro_w'), vett.last_bin(d, 'vet')
    rho = h['dens'].mean(axis=(0, 1))
    q = dict(rho=rho, v=h['velx'].mean(axis=(0, 1)),
             Tg=(float(p['hydro']['gamma']) - 1.0)*h['eint'].mean(axis=(0, 1))/rho/tu,
             Tr=(np.maximum(r['vet_e'].mean(axis=(0, 1)), 0.0)/ar)**0.25/tu)
    a = np.loadtxt(ref)
    x = vett.cell_centres(d)[0] - float(p['problem']['vet_shock_xs'])
    out = {}
    for n, (k, v) in enumerate(q.items()):
        e = np.interp(x, a[:, 0], a[:, n + 1])
        out['L1_' + k] = float(np.abs(v - e).mean()/np.abs(e).mean())
    return out


def t_idort_thermal_eq2(c):
    """hot gas cooling into radiation at large steps (implicit_cfl 1.6): T(t) and the
    total energy against the exact ODE"""
    errT, errE = relax_errors(c.run('idort_thermal_eq2.athinput', 'run'))
    return dict(errT=errT, dEtot=errE)


def t_line_uniform(c):
    """closure_line_limit in idort_thermal_eq2's uniform box, E from 1 to 146 in the first
    steps: the shares come from round-off, another one in each cell (share: the largest
    mean of a set), and E must stay uniform (dE: the largest |E/<E> - 1| of any step)"""
    d = c.run('idort_thermal_eq2.athinput', 'run', {
        'rad_vet/closure_line_limit': 'true', 'rad_vet/verbose': 1, 'time/nlim': 10,
        'output1/dcycle': 1})
    e = [vett.read_bin(f)['vet_e'] for f in vett.bins(d, 'vet')]
    a = [float(x) for x in re.findall(r'closure line cycle \d+: mean share (\S+),',
                                      open(os.path.join(d, 'run.log')).read())]
    return dict(dE=float(max(np.abs(x/x.mean() - 1.0).max() for x in e)),
                sets=len(e), share_min=min(a), share=max(a))


def t_x1_ends(c):
    """a hot body in an empty box periodic in x1 and x2, c dt = 1 box: what enters at an x1 end
    is what leaves the other one after any number of rounds.  Body and box are their own mirror
    image in x2, so E and the lines' J must be too, to the round-off of the lines' floats: light
    that enters before it has settled is not (mirror: the largest |a - a mirrored| over the
    largest a of any step)"""
    d = c.run('x1_ends.athinput', 'run', {'rad_vet/verbose': 1})
    out = {}
    for tag, var, k in (('E', 'vet', 'vet_e'), ('J', 'vet_vsc', 'vet_vj')):
        a = [vett.read_bin(f)[k] for f in vett.bins(d, var)[1:]]
        out['mirror_' + tag] = float(max(np.abs(x - x[:, ::-1]).max()/x.max() for x in a))
    out['warnings'] = warn(d)
    return out


# ---------------------------------------------------------------------------------------
# classic radiation tests

def x1prof(a, k):
    """x2-x3 mean profile of dump variable k."""
    return a[k].mean(axis=(0, 1))


def t_diffusion(c):
    """Gaussian pulse in a static pure scatterer: the variance grows at 2 D t,
    D = c/(3 rho kappa_s), from tau_cell = 1 (transport, for information) to 1e5
    (asymptotic preserving); errD = growth/(2 D t) - 1, L1 against the exact Gaussian
    (diffusion equation), the same pulse isotropic in 2-D (64^2) and a top-hat at
    tau_cell = 1e4: E must stay within [background, background + amplitude]."""
    out = {'errD': [], 'L1': [], 'warnings': 0}
    cases = [('tau1', 1.0, {}), ('tau10', 10.0, {}), ('tau1e3', 1e3, {}),
             ('tau1e5', 1e5, {}), ('2d', 1e3, {'mesh/nx2': 64, 'meshblock/nx2': 64,
                                               'mesh/nx1': 64, 'meshblock/nx1': 64,
                                               'mesh/layout_tile': 16,
                                               'problem/pulse_1d': 'false'}),
             ('tophat', 1e4, {'problem/vet_test': 'tophat'})]
    for tag, tc, o in cases:
        n = o.get('mesh/nx1', 128)
        D = 1.0/(3.0*tc*n)
        t = 5e-4/(2.0*D)                    # 2 D t = 5e-4: the variance grows by 40 %
        d = c.run('rad_diffusion.athinput', tag, dict({
            'rad_vet/kappa_s': tc*n, 'time/tlim': t, 'time/dt_fixed': t/100}, **o))
        out['warnings'] += warn(d)
        x, y, _ = vett.cell_centres(d)
        E = [m['vet_e'][0] if tag == '2d' else x1prof(m, 'vet_e')
             for m in (vett.read_bin(vett.bins(d, 'vet')[0]), vett.last_bin(d, 'vet'))]
        E = [e - 1e-3 for e in E]           # minus the background pulse_bg
        if tag == 'tophat':
            out['th_min'], out['th_max'] = float(E[1].min()), float(E[1].max() - 1.0)
            continue
        r2, nd = ((x[None, :] - 0.5)**2 + y[:, None]**2, 2) if tag == '2d' else \
            ((x - 0.5)**2, 1)
        var = [(e*r2).sum()/e.sum()/nd for e in E]   # per dimension
        s2 = 0.05**2 + 4.0*D*t
        ex = (0.05**2/s2)**(0.5*nd)*np.exp(-r2/s2)
        err = [float((var[1] - var[0])/(2.0*D*t) - 1.0),
               float(np.abs(E[1] - ex).sum()/ex.sum())]
        if tag in ('tau1', '2d'):
            out['errD_' + tag], out['L1_' + tag] = err
        else:
            out['errD'].append(err[0])
            out['L1'].append(err[1])
    return out


def t_radshock(c, m=2):
    """the Lowrie & Edwards shocks of idort_radshock_m* (same reference) with the
    production closure (closure_form default, not eddington): L1 of rho, v, T_gas, T_rad;
    E > 0"""
    out = t_idort_radshock(c, m, 'rad_radshock_m%s.athinput')
    d = os.path.join(c.dir, 'run')
    out.update(Emin=float(vett.last_bin(d, 'vet')['vet_e'].min()), warnings=warn(d))
    return out


def t_radshock_m5(c):
    return t_radshock(c, 5)


def t_marshak(c):
    """non-equilibrium Marshak wave (constant c_v): no analytic solution, so robustness +
    a regression value: E and T_gas positive and bounded by the bath (maximum principle;
    Emax, Tmax relative to E_b, T_b), E non-increasing into the slab up to round-off
    (Erise: largest increase / E_b), and the front x_f (T_gas = T_b / 2) at t = 200.
    ray_lc_hold = 0 (the old light at every crossing): held as one straight line over about
    c dt (64 cells here) it lies above zero in the dark ahead of the front (Erise 1.3e-10,
    in doubles too)."""
    d = c.run('rad_marshak.athinput', 'run', {'rad_vet/ray_lc_hold': 0})
    m, h = vett.last_bin(d, 'vet'), vett.last_bin(d, 'hydro_w')
    p = vett.parse_deck_text(open(os.path.join(d, 'in.athinput')).read())
    eb = float(p['rad_vet']['implicit_ebath_x1min'])
    tb = (eb/float(p['rad_vet']['arad']))**0.25
    E, T = x1prof(m, 'vet_e'), (2.0/3.0)*x1prof(h, 'eint')/x1prof(h, 'dens')
    x = vett.cell_centres(d)[0]
    i = int(np.argmax(T < 0.5*tb))
    xf = x[i - 1] + (x[i] - x[i - 1])*(T[i - 1] - 0.5*tb)/(T[i - 1] - T[i])
    return dict(Emin=float(m['vet_e'].min()), Tmin=float(T.min()), Emax=float(E.max()/eb),
                Tmax=float(T.max()/tb), Erise=float(max(np.diff(E).max(), 0.0)/eb),
                x_front=float(xf), warnings=warn(d))


def t_axis_exchange(c):
    """the same moving gas with feedback on a periodic 12^3 box (a radiating wave of
    amplitude 0.3, tau_cell ~ 1, 8 cycles) along x1, x2 and x3, and along the diagonal:
    the largest difference of rho, v, T, E, F over the field's maximum after the axes are
    exchanged, x2 against x3 (_23) and x1 against x2 (_12).  _12 is reported only:
    the lines are not the same after x1 and x2 are exchanged."""
    n, out = 12, dict(warnings=0)
    o = {'mesh/nghost': 3, 'mesh/nx1': n, 'mesh/nx2': n, 'mesh/nx3': n,
         'meshblock/nx1': n, 'meshblock/nx2': n, 'meshblock/nx3': n,
         'mesh/layout_tile': n, 'time/tlim': 1e30, 'time/nlim': 8,
         'problem/radwave_eig': 'false', 'problem/radwave_amp': 0.3,
         'rad_vet/kappa_p': 5, 'rad_vet/kappa_s': 7}
    V = (('velx', 'vely', 'velz'), ('vet_f1', 'vet_f2', 'vet_f3'))

    def state(d):
        a = dict(vett.read_bin(vett.bins(d, 'vet')[-1]))
        a.update(vett.read_bin(vett.bins(d, 'hydro_w')[-1]))
        a['T'] = a['eint']/a['dens']
        return a

    def diff(a, b, p, q):   # a against b with axes p, q (0: x1) exchanged
        m = 0.0
        for k in ('dens', 'T', 'vet_e'):
            m = max(m, np.abs(a[k] - b[k].swapaxes(2-p, 2-q)).max()/np.abs(a[k]).max())
        e = {p: q, q: p}
        for v in V:
            s = max(np.abs(a[k]).max() for k in v)
            m = max([m] + [np.abs(a[v[i]] - b[v[e.get(i, i)]].swapaxes(2-p, 2-q)).max()/s
                           for i in range(3)])
        return float(m)

    r = {}
    for w in ('x1', 'x2', 'x3', 'xyz'):
        d = c.run('wave_cart.athinput', w, dict(o, **{'problem/radwave_dir': w}))
        out['warnings'] += warn(d)
        r[w] = state(d)
    out['sc_23'] = max(diff(r['x2'], r['x3'], 1, 2), diff(r['xyz'], r['xyz'], 1, 2))
    out['sc_12'] = max(diff(r['x1'], r['x2'], 0, 1), diff(r['xyz'], r['xyz'], 0, 1))
    out['acts'] = float(np.ptp(r['xyz']['vet_e'])/r['xyz']['vet_e'].max())
    return out


def t_advect_uniform(c):
    """uniform thick medium moving at 0.01 c, at the coupling's fixed point: the largest
    relative change of T_gas and E over the run (dumps every 2e-8 s)."""
    d = c.run('rad_advect_uniform.athinput', 'run')
    T0, dT, dE = None, 0.0, 0.0
    for fm, fh in vett.pairs(vett.bins(d, 'vet'), vett.bins(d, 'hydro_w')):
        m, h = vett.read_bin(fm), vett.read_bin(fh)
        T = h['eint']/h['dens']
        if T0 is None:
            T0, E0 = T.mean(), m['vet_e'].mean()
        dT = max(dT, float(np.abs(T/T0 - 1.0).max()))
        dE = max(dE, float(np.abs(m['vet_e']/E0 - 1.0).max()))
    return dict(dT=dT, dE=dE, warnings=warn(d))


PULSE = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ref', 'advect_pulse.npz')


def t_advect_pulse(c):
    """advecting radiation pulse (dynamic diffusion): the pulse moving at v against the
    same pulse at rest, shifted by v t (periodic): L1 = sum |T_v(x + v t) - T_0(x)| /
    sum |T_0 - T_bg| of the gas temperature at each dump.
    L1_exact_moving, L1_exact_rest: each run against ref/advect_pulse.npz at the end, the
    same sums: an own 1-D solver (ref/make_pulse_ref.py), which at small amplitude gives the
    exact spreading Gaussian.  It sees what both runs have in common."""
    a = c.run('rad_advect_pulse.athinput', 'moving')
    b = c.run('rad_advect_pulse.athinput', 'rest', {'problem/pulse_v': 0.0})
    m, r = pulse_exact(a, b)
    return dict(L1=pulse_L1(a, b), L1_exact_moving=m, L1_exact_rest=r,
                warnings=warn(a) + warn(b))


def pulse_L1(a, b):
    """advect_pulse's L1 at each dump: a the moving pulse's run, b the one at rest"""
    p = vett.parse_deck_text(open(os.path.join(a, 'in.athinput')).read())
    v, Tbg = float(p['problem']['pulse_v']), float(p['problem']['pulse_t0'])
    x = vett.cell_centres(a)[0]
    L = float(p['mesh']['x1max']) - float(p['mesh']['x1min'])
    out = []
    for fa, fb in list(vett.pairs(vett.bins(a, 'hydro_w'), vett.bins(b, 'hydro_w')))[1:]:
        ha, hb = vett.read_bin(fa), vett.read_bin(fb)
        Ta, Tb = [x1prof(h, 'eint')/x1prof(h, 'dens')*2.0/3.0 for h in (ha, hb)]
        Ts = np.interp(x + v*ha['time'], x, Ta, period=L)
        out.append(float(np.abs(Ts - Tb).sum()/np.abs(Tb - Tbg).sum()))
    return out


def pulse_exact(a, b):
    """[moving, rest]: L1 of T of each of advect_pulse's two runs against ref/advect_pulse.npz
    at the end, over the same sum as pulse_L1's"""
    p = vett.parse_deck_text(open(os.path.join(a, 'in.athinput')).read())
    v, Tbg = float(p['problem']['pulse_v']), float(p['problem']['pulse_t0'])
    z, out = np.load(PULSE)['y'], []             # rho, rho T: means over 1024 cells of x > 0
    for d, u in ((a, v), (b, 0.0)):
        h = vett.read_bin(vett.bins(d, 'hydro_w')[-1])
        y = np.roll(np.concatenate([z[:, ::-1], z], 1), int(round(u*h['time']/0.25)), 1)
        y = y.reshape(2, len(vett.cell_centres(d)[0]), -1).mean(2)
        T, Te = x1prof(h, 'eint')/x1prof(h, 'dens')*2.0/3.0, y[1]/y[0]
        out.append(float(np.abs(T - Te).sum()/np.abs(Te - Tbg).sum()))
    return out


def shadow_cells(x, y, x0=0.5, ax=0.1, ay=0.06, ymax=0.12, n=241):
    """(umbra, lit) masks: cells outside the clump (D >= 1.5) every straight sight line of
    which (in the x-y plane) to the illuminated face x = 0, |y0| <= ymax, crosses the
    clump core D < 1 (umbra); cells no sight line of which comes within D < 2 (lit)."""
    X, Y = np.meshgrid(x, y)
    y0 = np.linspace(-ymax, ymax, n)
    s = np.linspace(0.0, 1.0, 400)
    dmin = np.full(X.shape + (n,), np.inf)
    for k in range(n):   # D along the segment (0, y0) -> (x, y)
        px = X[..., None]*s
        py = y0[k] + (Y[..., None] - y0[k])*s
        dmin[..., k] = np.sqrt(((px - x0)/ax)**2 + (py/ay)**2).min(axis=-1)
    own = np.sqrt(((X - x0)/ax)**2 + (Y/ay)**2)
    return (dmin < 1.0).all(axis=-1) & (own >= 1.5), (dmin >= 2.0).all(axis=-1)


def t_shadow(c):
    """shadow of an opaque clump against the same run without the clump (shadow_ratio =
    1) after 3 light-crossing times (steady): umbra = sum E / sum E_noclump over the
    geometric umbra behind the clump (the radiation left in its shadow); lit_err = max |E
    / E_noclump - 1| where no sight line to the illuminated face comes near the clump (D
    >= 2).  The lines' angle .3 is named: the bound on umbra is the exact light's own
    scatter with that many directions."""
    o = {'rad_vet/ray_lc_ang': 0.3}
    a = c.run('rad_shadow.athinput', 'clump', o)
    b = c.run('rad_shadow.athinput', 'noclump', dict(o, **{'problem/shadow_ratio': 1.0}))
    x, y, _ = vett.cell_centres(a)
    um, lit = shadow_cells(x, y)
    ea, eb = (vett.last_bin(z, 'vet')['vet_e'][0] for z in (a, b))
    return dict(umbra=float(ea[um].sum()/eb[um].sum()),
                lit_err=float(np.abs(ea[lit]/eb[lit] - 1.0).max()),
                n_umbra=int(um.sum()), n_lit=int(lit.sum()), warnings=warn(a) + warn(b))


# ---------------------------------------------------------------------------------------

# ---------------------------------------------------------------------------------------
# the star tests: the production star deck's settings on a small spherical-polar wedge
# (a binary built with -D PROBLEM=star_vet, --star-exe; the opacity and profile tables of
# inputs/stars/star3d_data are linked into the run directory)

STAR_DATA = os.path.abspath(os.path.join(
    HERE, '..', '..', 'inputs', 'stars', 'star3d_data'))
# columns of the histories compared with ref/star_smoke.*.hst (Lz and the momenta of the
# unrotating star are sums of cancelling noise and are left out)
STAR_COLS = {'hydro': ('mass', 'tot-E', '1-KE', '2-KE', '3-KE'),
             'user': ('time', 'dt', 'L_bot', 'L_midLab', 'L_intLab', 'L_top', 'L_in',
                      'E_rad', 'e_gas', 'M_tot', 'Etot', 'KE_int', 'L_midE', 'L_intE')}


def star_run(c, sub, over, ranks=1, restart=None, g='sp', wait=False):
    """star_small (sp), or the reduced RSG deck on the cubed sphere, 6 ranks (cs).  A
    star's wall tables must hold their donor sums (vett.WALLS)"""
    d = os.path.join(c.top, sub)
    os.makedirs(d, exist_ok=True)
    if not os.path.exists(os.path.join(d, 'star3d_data')):
        os.symlink(STAR_DATA, os.path.join(d, 'star3d_data'))
    deck = 'star_small.athinput' if g == 'sp' else os.path.abspath(
        os.path.join(STAR_DATA, '..', 'star3d_cs_small.athinput'))

    def walls_whole(d, log):
        if vett.WALLS in log:
            raise RuntimeError('%s: %s' % (sub, vett.WALLS))
    # (under_mhd: a restart's keys are read by the deck's names)
    return c.on(c.star).run('' if restart and c.field is None else deck, sub, over,
                            ranks=6 if g == 'cs' else ranks, restart=restart, wait=wait,
                            env_add={'GPU_MAX_HW_QUEUES': '2'}, check=walls_whole)


def t_star_face_light(c):
    """the light of a coarse stellar surface (the balanced start of star_layer_sp, cells
    about one optical depth deep at tau 1): the largest difference between a cell's flux,
    which drives the gas, and the mean of its two faces' energy flux (r^2 F), relative, at
    optical depths 10 to 0.1 (dF)."""
    keys = {k: None for k in ('star_ic_profile_file', 'star_ic_profile_rho_thr',
                              'star_ic_profile_seed_group', 'star_ic_profile',
                              'star_ic_profile_gext')}
    keys.update({k: 'true' for k in ('star_ic_balance', 'star_ic_aref_share',
                                     'star_ic_balance_ghost', 'star_ic_equil',
                                     'star_ic_equil_last_march', 'star_ic_equil_accel')})
    keys.update({'star_ic_balance_t': 'newton', 'star_ic_balance_pin': 'anchor',
                 'star_ic_equil_maxit': 1})
    d = star_run(c, 'run', dict({
        'time/nlim': 1, 'output2/dcycle': 1,
        'output3/dcycle': 1, 'rad_vet/steady_tol': 1.0e-8,
        'output8/file_type': 'bin', 'output8/variable': 'vet_face',
        'output8/bin_double': 'true', 'output8/dcycle': 1},
        **{'problem/' + k: w for k, w in keys.items()}))
    e, h = vett.last_bin(d, 'vet'), vett.last_bin(d, 'hydro_w')
    f = vett.last_bin(d, 'vet_face')['vet_fx1'].mean((0, 1))
    xf = h['_x1f'].ravel()
    r = 0.75*(xf[1:]**4 - xf[:-1]**4)/(xf[1:]**3 - xf[:-1]**3)
    tau = 0.34*h['dens'].mean((0, 1))*np.diff(xf)
    tau = np.cumsum(tau[::-1])[::-1] - 0.5*tau
    lum = f*xf[:-1]**2   # (through the cells' low faces)
    q = e['vet_f1'].mean((0, 1))[:-1]*r[:-1]**2/(0.5*(lum[1:] + lum[:-1])) - 1.0
    return {'dF': float(np.abs(q[(tau[:-1] > 0.1) & (tau[:-1] < 10.0)]).max())}


def t_star_layer(c, g='sp'):
    """the balanced start (newton at the anchor, the run's own reference force and wall
    ghosts, one round of star_ic_equil on sp) with the damping layer, the star at rest:
    inside the lowest cells, and on sp also in 4 cells attached below the inner wall. v:
    the largest velocity over the sound speed inside the star after 20 cycles (cs: 4),
    L: the largest |L / L_in - 1| over the history (sp: L_mid, at 2.4e12 cm, attached
    also the star's own inner wall, L_r0; cs: L_bot, the gas carries the flux farther
    out); maxdiff: a restart from the middle against the straight run, also of
    star_ic_equil starts whose balance ends with its first round (Phi_eff is then the
    column's own): first, and on sp mag, the same with <mhd> and the seed field (their v
    and L are no measure)."""
    keys = {'star_ic_balance': 'true', 'star_ic_balance_t': 'newton',
            'star_ic_balance_pin': 'anchor', 'star_ic_aref_share': 'true',
            'star_damp_gmax': 3}
    out, o = {'warnings': 0}, {}
    if g == 'sp':
        keys.update({k: None for k in ('star_ic_profile_file', 'star_ic_profile_rho_thr',
                                       'star_ic_profile_seed_group', 'star_ic_profile',
                                       'star_ic_profile_gext')})
        keys.update({'star_ic_balance_ghost': 'true', 'star_ic_equil': 'true',
                     'star_ic_equil_last_march': 'true', 'star_ic_equil_accel': 'true',
                     'star_ic_equil_maxit': 1, 'star_damp_n': 3.0e-5})
        o = {'rad_vet/steady_tol': 1.0e-8, 'time/nlim': 20, 'output2/dcycle': 10,
             'output3/dcycle': 10, 'output9/file_type': 'rst', 'output9/dcycle': 10}
        head = {'mesh/nx1': 260, 'meshblock/nx1': 260, 'mesh/x1_head_n': 4,
                'mesh/x1_head_d': 6.0e10, 'problem/star_damp_head': 'true',
                'rad_vet/implicit_flux_x1min': 2.5089835600e13}
        no = {'problem/star_damp_head': 'false'}
        arms = {'in': no, 'below': head,
                'first': dict(no, **{'problem/star_ic_equil_tol': 1.0})}
        arms['mag'] = dict(arms['first'], **{'hydro/merge_lat_' + k: None for k in (
            'rc', 'f', 'one', 'diag')})
    else:
        keys.update({'star_damp_n': 1.0e-6, 'star_seed': 0.0})
        o = {'time/nlim': 4, 'output2/dcycle': 4, 'output3/dcycle': 4,
             'output5/dcycle': 2}
        no = {'problem/star_damp_head': 'false'}
        arms = {'in': no, 'first': dict(no, **{'problem/star_ic_equil' + k: v for k, v in (
            ('', 'true'), ('_last_march', 'true'), ('_accel', 'true'), ('_maxit', 1),
            ('_tol', 1.0))})}
    o.update({'problem/' + k: v for k, v in keys.items()})

    def arm(tag, a):   # (a run, its restart, their numbers)
        out, w = {}, copy.copy(c)
        if tag == 'mag':
            w.field = {}
        d = star_run(w, tag, dict(o, **a), g=g)
        rst = os.path.abspath(vett.glob_rst(d)[1])   # (start, middle, end)
        r = star_run(w, tag + '_rst', {'time/nlim': o['time/nlim']}, restart=rst, g=g)
        out['maxdiff_' + tag] = vett.compare_dirs(d, r, last_only=True)[1]
        if tag in ('first', 'mag'):
            return dict(out, warnings=warn(d, r))
        h = vett.last_bin(d, 'hydro_w')
        cs = np.sqrt((10.0/9.0)*h['eint']/h['dens'])
        v = np.sqrt(h['velx']**2 + h['vely']**2 + h['velz']**2)/cs
        rin = h['_x1v'] < (2.4e12 if g == 'sp' else 4.0e13)
        out['v_' + tag] = float(v[:, :, rin].max())
        hst = glob.glob(os.path.join(d, '*.user.hst'))[0]
        lin = hst_col(hst, 'L_in')
        for k in (('L_bot',) if g == 'cs' else ('L_midLab',)) + (
                ('L_r0',) if tag == 'below' else ()):
            out['%s_%s' % (k.replace('Lab', ''), tag)] = float(np.abs(
                hst_col(hst, k)/lin - 1.0).max())
        return dict(out, warnings=warn(d, r))
    for x in [pool.later(lambda q=q: arm(*q)) for q in arms.items()]:
        out.update(x, warnings=out['warnings'] + x['warnings'])
    return out


def dt_ladder(c, s, hst, zones, out, n=8, ranks=1, tag='', star=False,
              rst_out='output9', ks=(3, 2, 1, 0)):
    """n steps of 0.9 of its last dt from the end state of run s, at dt, dt/2, dt/4, dt/8
    (dt/2^k for the k of ks, the shortest step first): out gets the mean differences of
    neighbouring steps over the mean value (err_*) and their orders, of v_r, F_r, E and T
    in the x1 cells of each zone.  The steps are counted: up to a time, round-off decides
    whether one more of 1e-11 s follows the last, and F_r at the surface moves by 5.6e-7
    over it (more than dt/4 against dt/8)."""
    h = vett.read_hst(glob.glob(os.path.join(s, hst))[0])[1]
    dt, rst = 0.9*h[-1, 1], os.path.abspath(vett.glob_rst(s)[-1])
    n0 = vett.read_bin(vett.bins(s, 'vet')[-1])['cycle']
    # all at once, the longest first; run s's wall per step sets their timeouts (n 2^k
    # steps each; 5 x the measured cost + 10 min, at least 3600 s)
    step = c.walls[s]/n0
    dirs = ['%sdt%d' % (tag, 2**k) for k in ks]
    for d in dirs:
        os.makedirs(os.path.join(c.dir, d))
        if star:
            os.symlink(STAR_DATA, os.path.join(c.dir, d, 'star3d_data'))

    def spec(k, d, timeout):
        return ('', d, {
            'time/dt_fixed': repr(float(dt/2**k)), 'time/tlim': 1.0e30,
            'time/nlim': n0 + n*2**k, rst_out + '/dcycle': 1000000},
            {'restart': rst, 'ranks': ranks, 'timeout': timeout})
    ds = c.on(c.star if star else c.exe).runs([
        spec(k, d, max(3600, int(5*step*n*2**k) + 600))
        for k, d in zip(ks, dirs)], at_once=4)   # (the shortest step first)
    f = []
    for d in ds[::-1]:
        m, w = [{q: np.stack([g[q] for _, g in vett.read_blocks(vett.bins(d, v)[-1])])
                 for q in qs} for v, qs in (('vet', ('vet_f1', 'vet_e')),
                                            ('hydro_w', ('velx', 'eint', 'dens')))]
        f.append({'vr': w['velx'], 'F': m['vet_f1'], 'E': m['vet_e'],
                  'T': w['eint']/w['dens']})
    out['warnings'] = out.get('warnings', 0) + warn(s, *ds)
    for z, q in zones:
        out['vrms_' + z] = float(np.sqrt((f[-1]['vr'][..., q]**2).mean()))
        for v in ('vr', 'F', 'E', 'T'):
            nm = np.abs(f[-1][v][..., q]).mean()
            e = [float(np.abs(a[v] - b[v])[..., q].mean()/nm) for a, b in zip(f, f[1:])]
            out['err_%s_%s' % (v, z)] = e
            out['order_%s_%s' % (v, z)] = [float(np.log2(a/b)) for a, b in zip(e, e[1:])]
    return out


# (a moving star: a looser stop than this shows as order 0.2 to 0.6)
STOP = {'rad_vet/newton_tol': 1e-14, 'rad_vet/newton_dv_tol': 1e-12}


def t_order_star_column(c, g='sp'):
    """order in time of a star column: star_small with its 5 % cell noise and the damping
    layer of the launch decks, merging off, tight solves, 60 steps from a fresh start,
    then dt_ladder's 8 steps from that one state.  Zones: damp, x1 cells 4 - 7, the layer;
    star, cells 16 - 47, above it (farther up the gas is too slow: in a float build the
    differences end in round-off); top, from cell 150 to the last one above the density
    floor, 178 (reported only, open: F_r and E differ more between dt/8 and dt/16, 33
    and 16 s, than between dt/4 and dt/8, and go down again from there on; light needs
    23 s from the surface to cell 200).  Cells 179 - 199 are floor gas and not judged:
    v_r there is one step's kick, first order whatever the scheme (cs: cells 150 - 199).
    With a first-order reference force star is 1.2 to 1.4 on the finest pair, with a
    first-order damping damp is 1.0.  cs: the reduced RSG deck on the
    cubed sphere, its seed (1 %) over the whole star (band = old: n2 seeds cells 134 -
    161 alone, the rest at rest), a fixed ray set, 20 steps; vrms: the zones' v_r.  Its
    merged groups (8, 4, 2 cells wide up to x1 cells 1, 11, 26) are one cell of the
    radiation solve (merge_lat_one): with the older merging v_r was 0.1 to 0.6 there.
    Zones wall, cells 0 - 2, and merge, 12 - 14, just above the change from 4 to 2: E is
    still first order in part (its shell mean, errors 1e-9 and 2e-8), "open" bounds.
    order_vr_wall is taken over all the halvings together, pairs_vr_wall one by one.
    order_vr_damp and order_F_damp of cs also, down to dt/16.  Reason: the layer is 4 cells
    of a star with cell noise, so one halving's order there is a noisy number.  With eight
    seeds of the noise a single halving gave 1.82 to 2.15 (standard deviation 0.05 to 0.10),
    all the halvings together 1.94 to 2.04 (0.03), mean 1.98; before the balance from cell
    means 1.86 to 2.09 (0.03 to 0.05) and 1.94 to 2.02 (0.02), mean 1.98.  A first-order
    damping gives 1.0.  The other zones and E, T are judged to dt/8."""
    o = {'time/nlim': 60, 'output2/dcycle': None,
         'output3/dcycle': None, 'output2/dt': 1.0e30, 'output3/dt': 1.0e30,
         'problem/star_damp_n': 3.0e-5, 'problem/star_damp_gmax': 1,
         'problem/star_damp_d': 1.5, 'problem/star_damp_l': 16}
    if g == 'sp':
        o.update({'hydro/merge_lat_f': '1,1,1', 'output9/file_type': 'rst',
                  'output9/dcycle': 60})
    else:
        o.update({'time/nlim': 20, 'output5/dcycle': 20,
                  'problem/star_damp_n': 1.0e-6, 'problem/star_seed': 1.0e-2,
                  'problem/star_seed_rlo': 1.8e12, 'problem/star_seed_band': 'old',
                  'problem/star_seed_lmin': None, 'problem/star_seed_lmax': None,
                  'hydro/merge_lat_one': 'true'})
    st = dict(TIGHT, **STOP)
    if g == 'cs':   # (at the wall v_r is 100 cm/s: 1e-12 is 1/2 of the finest difference)
        st.update({'rad_vet/newton_dv_tol': 1e-14, 'rad_vet/newton_conv_max': 1e-14,
                   'rad_vet/solver_tol': 1e-15})
    s = star_run(c, 'start', dict(o, **st), g=g)
    out = {'layer': 'star_damp: layer' in open(os.path.join(s, 'run.log')).read()}
    top = 200
    if g == 'sp':
        r = np.stack([b['dens'] for _, b in vett.read_blocks(vett.bins(s, 'hydro_w')[-1])])
        top = 150 + int((r[..., 150:200].min((0, 1, 2)) > 1.0001*r.min()).sum())
        out['top_last'] = top - 1
    z = (('damp', slice(4, 8)), ('star', slice(16, 48)), ('top', slice(150, top)))
    if g == 'cs':
        z += (('wall', slice(0, 3)), ('merge', slice(12, 15)))
    dt_ladder(c, s, '*.hydro.hst', z, out, ranks=1 if g == 'sp' else 6, star=True,
              rst_out='output9' if g == 'sp' else 'output5',
              ks=(3, 2, 1, 0) if g == 'sp' else (4, 3, 2, 1, 0))
    if g == 'cs':   # (one halving scatters by +- .1 in the wall's three cells)
        for q in ('vr_damp', 'F_damp'):
            e = out['err_' + q]
            out['pairs_' + q] = out['order_' + q]
            out['order_' + q] = float(np.log2(e[0]/e[-1])/(len(e) - 1))
        for q in [q[4:] for q in out if q.startswith('err_')]:   # (the others: to dt/8)
            if q not in ('vr_damp', 'F_damp'):
                out['err_' + q] = out['err_' + q][:3]
                out['order_' + q] = out['order_' + q][:2]
        e = out['err_vr_wall']
        out['pairs_vr_wall'] = out['order_vr_wall']
        out['order_vr_wall'] = float(np.log2(e[0]/e[-1])/(len(e) - 1))
    return out


def t_restart_packed(c):
    """packed restart files (<output>/compress): the rotating shell on 4 MeshBlocks, 2
    ranks, 4 cycles straight, which write a plain file at cycle 2, against 2 + a restart
    from the plain and from a packed file on 4 ranks and on 1 rank; the packed file holds
    less than the plain one (ratio) and gives the same."""
    o = {'mesh/nx2': 16, 'mesh/nx3': 16, 'mesh/ix2_bc': 'periodic', 'mesh/ox2_bc':
         'periodic', 'meshblock/nx2': 8, 'meshblock/nx3': 8, 'time/nlim': 4,
         'output9/file_type': 'rst', 'output9/dcycle': 2}
    a = c.run('shell_sp.athinput', 'straight', dict(o, **{'output9/compress': 'false'}),
              ranks=2)
    size, out, runs = {}, {'warnings': 0}, []
    d = c.run('shell_sp.athinput', 'packed', dict(o, **{
        'time/nlim': 2, 'output9/compress': 'true'}), ranks=2)
    for tag, x in (('plain', a), ('packed', d)):
        rst = os.path.abspath(vett.glob_rst(x)[1])   # (the start, cycle 2)
        size[tag] = os.path.getsize(rst)
        runs += [('%s_np%d' % (tag, n), c.run('', '%s_np%d' % (tag, n), {
            'time/nlim': 4, 'output9/dcycle': 1000}, restart=rst, ranks=n)) for n in (4, 1)]
    for t, r in runs:
        out['maxdiff_' + t] = vett.compare_dirs(a, r, last_only=True)[1]
    out['warnings'] = warn(a) + sum(warn(r) for _, r in runs)
    out['ratio'] = size['packed']/size['plain']
    return out


def t_x1_blocks_star(c):
    """star_small (star_vet, the drive's ledger and live gravity on) with 2 MeshBlocks
    along x1 against 1, <mesh>/layout_tile_x1 64, 4 cycles: dumps and histories bitwise
    (maxdiff_x1), the drive's log byte for byte (drive_log_equal); 2 along x1 on 2 ranks
    (maxdiff_ranks);
    2 along x1 straight vs 2 cycles + a restart to 4 (maxdiff_restart); no CLEAN
    WARNING.  With a pool 2 along x1 on 2 ranks and a restart on 1 at once
    (geotests.together)."""
    o = {'time/nlim': 4, 'meshblock/nx2': 4, 'meshblock/nx3': 4, 'mesh/layout_tile': 4,
         'mesh/layout_tile_x1': 64, 'output2/dcycle': 2, 'output3/dcycle': 2,
         'problem/star_drive_ledger': 'true', 'problem/star_gm_live': 'true'}
    a = star_run(c, 'x1', dict(o, **{'meshblock/nx1': 256}))
    o2, w = dict(o, **{'meshblock/nx1': 128}), {'output9/file_type': 'rst',
                                                'output9/dcycle': 2}

    def drive(*ds):
        logs = [open(os.path.join(d, 'bsg3d.stardrive.txt')).read() for d in (a, *ds)]
        return int(logs[1:] == logs[:-1])

    def on(c, d, sub):   # (from the file of step 2 to step 4)
        return star_run(c, sub, {'time/nlim': 4, 'output9/dcycle': 1000},
                        restart=os.path.abspath(vett.glob_rst(d)[1]))

    def single(c):
        b, b2 = star_run(c, 'x2', o2), star_run(c, 'x2_np2', o2, ranks=2)
        r = on(c, star_run(c, 'x2_half', dict(o2, **w, **{'time/nlim': 2})), 'x2_rst')
        said.append((b, b2))
        return dict(maxdiff_x1=vett.compare_dirs(a, b)[1],
                    maxdiff_ranks=vett.compare_dirs(b, b2)[1],
                    maxdiff_restart=vett.compare_dirs(b, r, last_only=True)[1])
    said = []
    if 'VETT_POOL' in os.environ:
        said = [(star_run(c, 'x2_all', dict(o2, **w), ranks=2),)]
    out = geotests.together(c, ['maxdiff_x1', 'maxdiff_ranks', 'maxdiff_restart'], lambda: [
        (said[0][0], a, False), (on(c, said[0][0], 'x2_all_rst'), a, True)], single)
    return dict(out, drive_log_equal=drive(*said[0]), warnings=warn(a, *said[0]))


def star_dev(d, ref, row0=0, rows=None):
    """largest |x - x_ref| / max|x_ref| of the STAR_COLS histories of run d against ref (a
    run directory, or None: ref/star_smoke.*.hst) from history row row0 on (rows: only that
    many) -> (dev, worst column).  Against the stored history L_intE replaces L_intLab
    (one number)"""
    dev, worst = 0.0, ''
    for kind, cols in STAR_COLS.items():
        cols = [q for q in cols if not (ref is None and q == 'L_intLab')]
        lab, a = vett.read_hst(os.path.join(d, 'bsg3d.%s.hst' % kind))
        rl, r = vett.read_hst(os.path.join(ref, 'bsg3d.%s.hst' % kind) if ref else
                              os.path.join(HERE, 'ref', 'star_smoke.%s.hst' % kind))
        if a.shape != r.shape:
            raise RuntimeError('%s history: %s rows x columns, reference %s' % (
                kind, a.shape, r.shape))
        for q in cols:
            x, y = a[row0:, lab.index(q)], r[row0:, rl.index(q)]
            m = np.abs(y).max()
            v = float(vett.absdiff(vett.absdiff(x, y)[:rows].max()/m, 0.0))
            if v > dev:
                dev, worst = v, q
    return dev, worst


SMOKE = {'rad_vet/advect_face': 'hydro', 'rad_vet/ray_lc_ang': 0.3, 'rad_vet/ray_lc_old': 3}


def t_star_smoke(c):
    """the star_small deck (decks/star_small.athinput, 256 x 8 x 8; the decided production
    scheme keys and tables) for 20 cycles against the stored history: dev = largest
    |x - x_ref| / max|x_ref| over the columns STAR_COLS and all rows.  The stored history
    is a CFL-step answer, whose time error is larger than the bound.  It guards the stars'
    recipe (advect_face = hydro, the faces by optical depth, the code defaults); its start
    is cell noise, so it cannot tell which form is right (star_wave can).  Judged from
    cycle 9 on (history row = cycle), for every kind of rays: cycles 3-8 measure the
    start-up (the light of the noise start settling, where the ray scheme alone moves
    L_top by a share that flips sign with the resolution), not the scheme; short
    characteristics' own L_top error is below the limit from about cycle 9. The earlier
    cycles are printed by cycle, not judged. Stored with the lines (angle .3, stored light,
    named here), so the bound guards against change, not accuracy."""
    d = star_run(c, 'run', SMOKE)
    out = {'warnings': warn(d)}
    out['dev'], out['worst'] = star_dev(d, None, row0=9)
    for n in range(3, 9):
        print('cycle %d (start-up, not judged): dev %.3g worst %s' % (
            (n,) + star_dev(d, None, row0=n, rows=1)))
    return out


def t_star_walk(c):
    """star_smoke's run against the history of the exact walk (ray_fvc, build trk_c, ref/
    star_walk.*.hst) from cycle 9 on, as star_smoke (history row = cycle): per column
    largest |x - x_walk| / max|x_walk|.  Before it the walk's own light swings (L_top 4.0e37
    to 1.3e38 in rows 6-7)."""
    d = star_run(c, 'run', SMOKE)   # (star_smoke's run)
    out = {'warnings': warn(d)}
    for h, cols in (('user', ('Etot', 'e_gas', 'E_rad', 'L_bot', 'L_midE', 'L_intE',
                              'L_top')), ('hydro', ('mass', '1-KE', '2-KE', '3-KE'))):
        la, a = vett.read_hst(os.path.join(d, 'bsg3d.%s.hst' % h))
        lb, b = vett.read_hst(os.path.join(HERE, 'ref', 'star_walk.%s.hst' % h))
        for n in cols:
            x, y = a[9:, la.index(n)], b[9:, lb.index(n)]
            out[n] = float(np.abs(x - y).max()/np.abs(y).max())
    return out


def t_star_stop(c):
    """star_small, 10 cycles, newton_conv_max at its default against 1e-10: err_E, the
    largest |E/E_tight - 1| of any cell in cycles 6-10 (in the start's first steps the
    budget's scale allows more, 1e-2).  A solve that stops on the change ratio of its
    first two passes (other closure, other opacities) leaves single cells unsettled."""
    e = []
    for sub, o in (('run', {}), ('tight', {'rad_vet/newton_conv_max': 1e-10})):
        d = star_run(c, sub, dict(o, **{'time/nlim': 10, 'output3/dcycle': 1}))
        v = [vett.read_bin(f) for f in vett.bins(d) if '.vet.' in f]
        e.append({x['cycle']: x['vet_e'] for x in v if x['cycle'] >= 6})
    return dict(err_E=max(float(abs(e[0][n]/e[1][n] - 1.0).max()) for n in e[1]),
                cycles=len(e[1]))


def t_star_stop_n(c, nlim=20):
    """star_stop over nlim cycles: err_E by cycle and the shell of the worst cell (no
    limit of its own)"""
    e = []
    for sub, o in (('run', {}), ('tight', {'rad_vet/newton_conv_max': 1e-10})):
        d = star_run(c, sub, dict(o, **{'time/nlim': nlim, 'output3/dcycle': 1}))
        v = [vett.read_bin(f) for f in vett.bins(d) if '.vet.' in f]
        e.append({x['cycle']: x['vet_e'] for x in v if x['cycle'] >= 1})
    r = {n: abs(e[0][n]/e[1][n] - 1.0) for n in sorted(e[1])}
    return dict(err_E=max(float(a.max()) for n, a in r.items() if n >= 6),
                by_cycle=['%d:%.1e@%d' % (n, a.max(), np.unravel_index(a.argmax(), a.shape)[2])
                          for n, a in r.items()])


def t_star_tols(c, tols=(1e-9, 1e-10, 3e-11, 1e-11, 3e-12), nlim=12):
    """star_small to nlim cycles at several newton_conv_max: by cycle, the largest change
    of E against the tightest (no limit)"""
    e = []
    for t in tols:
        d = star_run(c, 't%g' % t, {'time/nlim': nlim, 'output3/dcycle': 1,
                                    'rad_vet/newton_conv_max': t})
        v = [vett.read_bin(f) for f in vett.bins(d) if '.vet.' in f]
        e.append({x['cycle']: x['vet_e'] for x in v if x['cycle'] >= 2})
    return {'t%g' % t: ['%d:%.0e@%d' % (n, r.max(), np.unravel_index(r.argmax(), r.shape)[2])
                        for n in sorted(a) for r in [abs(a[n]/e[-1][n] - 1.0)]]
            for t, a in zip(tols[:-1], e)}


PATCH_REF = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ref',
                         'star_patch.npz')


def t_star_patch(c, nlim=20):
    """star_small with its deep layers in patches (star_ic_profile_amp .3) for nlim cycles.
    The patches lie under ~ 80 opaque shells, so from x1 cell 100 out the star is the
    symmetric one.  Against the shells' means of the finest line set (ref/star_patch.npz,
    make_star_patch_ref.py: 48 x 72 x 72 lines): dF, dE the largest error of a shell's mean
    flux and E, deep (cells 100-149) and through the photosphere to the top (150-255);
    spread: the largest max/min - 1 of E over a shell, there and in the top cell.  (A star
    whose lines were 51 % wrong here passed star_smoke and star_stop.)"""
    d = star_run(c, 'run', {'time/nlim': nlim, 'output3/dcycle': nlim,
                            'problem/star_ic_profile_amp': 0.3})
    v = vett.read_bin([f for f in vett.bins(d) if '.vet.' in f][-1])
    z = np.load(PATCH_REF)
    out = {'cycles': v['cycle'], 'warnings': warn(d)}
    for q, k in (('dF', 'vet_f1'), ('dE', 'vet_e')):
        r = np.abs(v[k].mean((0, 1))/z[k] - 1.0)
        out[q + '_deep'], out[q + '_phot'] = float(r[100:150].max()), float(r[150:].max())
    e = v['vet_e']
    r = e.max((0, 1))/e.min((0, 1)) - 1.0
    out.update(spread_deep=float(r[100:150].max()), spread_phot=float(r[150:-1].max()),
               spread_top=float(r[-1]))
    return out


def t_star_noscat(c):
    """star_small (opacity table) with vet_scatter = false, 4 cycles: the table path
    without the kappa_e split runs, rc 0 and no CLEAN WARNING."""
    d = star_run(c, 'run', {'rad_vet/vet_scatter': 'false', 'time/nlim': 4})
    log = open(os.path.join(d, 'run.log')).read()
    return dict(warnings=vett.warnings(log),
                cycles=max([int(n) for n in re.findall(r'cycle=([0-9]+)', log)] + [0]))


def t_star_wave(c):
    """star_small started with one smooth wave of the temperature (the same on every grid)
    instead of cell noise, advect_face = hydro, the faces by optical depth, 40 steps of
    164 s: the rms over time of L_bot, L_mid and L_intE less those of 1024 x 32 x 32 cells
    with dt/4 (ref/star_wave.txt), over the rms of these.  In the gravity of 0.99 M: the
    gas moves at the bottom too and carries light through the faces there (L_bot; in
    balance advect_face = mean would pass)."""
    d = star_run(c, 'run', {
        'problem/star_gm': 0.99*2.6542488e27,
        'problem/star_ic_profile': 'false', 'problem/star_ic_profile_seed_group': 'false',
        'problem/star_seed': 1e-2, 'problem/star_seed_nk': 1, 'problem/star_seed_kmin': 1,
        'problem/star_seed_kmax': 1, 'problem/star_seed_rad': 'true',
        'time/dt_fixed': 164, 'time/nlim': 40, 'output2/dcycle': 40, 'output3/dcycle': 40,
        'rad_vet/advect_face': 'hydro'})
    lab, a = vett.read_hst(os.path.join(d, 'bsg3d.user.hst'))
    # (from the second stored time on: at the first, 328 s, L still falls from the start's
    # jump, and the history's mean over a step is not the stored value at its end)
    r, a = np.loadtxt(os.path.join(HERE, 'ref', 'star_wave.txt'))[1:], a[4::2]
    out = {'warnings': warn(d),
           'dt': float(np.abs(a[:, 0] - r[:, 0]).max())}
    for n, q in enumerate(('L_bot', 'L_mid', 'L_intE'), 1):   # (the file's names)
        x = a[:, lab.index('L_midE' if q == 'L_mid' else q)] - r[:, n]
        out[q] = float(np.sqrt((x**2).mean()/(r[:, n]**2).mean()))
    return out


def cone_max(d, c_light):
    """max |F|/(c E) of the radiation dumps of run directory d."""
    m = 0.0
    for f in vett.bins(d, 'vet'):
        v = vett.read_bin(f)
        for r in v.get('_rows', [v]):   # (a layered mesh: its rows)
            f2 = r['vet_f1']**2 + r['vet_f2']**2 + r['vet_f3']**2
            m = max(m, float(vett.absdiff(np.sqrt(f2)/(c_light*r['vet_e']), 0.0).max()))
    return m


def cone_cuts(log):
    """the cell-solves flux_cone has cut (the report at the end of the run)."""
    r = re.search(r'flux_cone: cell-solves cut=(\d+)', log)
    return int(r.group(1)) if r else 0


def star_clumpy(c, sub, over):
    """star_small with a random density factor 0.5 .. 1.5 in every cell, 3 cycles -> (run
    directory, max |F|/(c E) of its dumps)."""
    d = star_run(c, sub, dict({'problem/star_ic_profile_amp': 1.0,
                               'problem/star_ic_profile_rho_thr': 1e-16, 'time/nlim': 3,
                               'output2/dcycle': 1, 'output3/dcycle': 1}, **over))
    return d, cone_max(d, 2.99792458e10)


def t_flux_cone(c):
    """the clumpy star: |F| <= c E in every cell of every dump (fmax, round-off), with the
    cone at work (cut, the cell-solves it cut), also on the stored state (dbg_cone_state:
    one cell at F_3 = 2 c E in cycle 2; its L_z goes to the L_z ledger, no rotation of the
    gas); no CLEAN WARNING."""
    d, fmax = star_clumpy(c, 'run', {'rad_vet/dbg_cone_state': 2})
    return {'fmax': fmax, 'cut': cone_cuts(open(os.path.join(d, 'run.log')).read()),
            'warnings': warn(d)}


def t_profile_seed(c):
    """star_small (star_ic_profile) with star_seed = 1e-3, star_seed_band = n2 and no
    profile noise, against no seed, at t = 0: the gas energy changes in the rows between
    rlo and rhi (the first and last seeded cell centre), in all of them (gaps), rho
    nowhere (drho); rms: the largest shell rms of de/e.  4 ranks vs 1 (maxdiff_ranks).
    Below optical depth 1000 only (star_tau_int): the iron layer.  dip: the growth rates of
    the log are smooth in l: the least rate over the smaller one of its two neighbours (a
    search that ends on a slower wave leaves a hole); unproven: layers whose fastest wave
    the count of eigenvalues does not confirm."""
    o = {'problem/star_ic_profile_amp': 0.0, 'problem/star_seed_band': 'n2',
         'problem/star_tau_int': 1000.0, 'time/nlim': 1,
         'meshblock/nx2': 4, 'meshblock/nx3': 4, 'mesh/layout_tile': 4,
         'output2/dcycle': 1, 'output2/bin_double': 'true'}
    d = [star_run(c, 'off', dict(o, **{'problem/star_seed': 0.0}))]
    for n in (1, 4):
        d.append(star_run(c, 'np%d' % n, dict(o, **{'problem/star_seed': 1e-3}), ranks=n))
    w = [vett.read_bin(vett.bins(q, 'hydro_w')[0]) for q in d[:2]]
    log = open(os.path.join(d[1], 'run.log')).read()
    g = [[float(x.split(':')[1]) for x in t.split()]
         for t in re.findall(r'star_vet:     rates by l:(.*)', log)]
    de = w[1]['eint']/w[0]['eint'] - 1.0
    r, on = w[0]['_x1v'], np.abs(de).max((0, 1)) > 0.0
    lo, hi = r[on].min(), r[on].max()
    return dict(rlo=float(lo), rhi=float(hi),
                gaps=int((~on[(r >= lo) & (r <= hi)]).sum()),
                rms=float(np.sqrt((de**2).mean((0, 1))).max()),
                dip=min(b/max(min(a, c), 1e-300)
                        for t in g for a, b, c in zip(t, t[1:], t[2:])),
                unproven=log.count('fastest wave is not proven'),
                drho=float(np.abs(w[1]['dens'] - w[0]['dens']).max()),
                maxdiff_ranks=vett.compare_dirs(d[1], d[2])[1])


def t_state_reject(c):
    """flux_cone's star with one failed stage in cycle 2, once (time/dt_retry_force_stage,
    _force_be): a stage 1 and a stage 2 one (1 and 2 ranks) are redone by backward Euler,
    which reads nothing of the discarded attempt: after stage 2 bitwise as after stage 1
    (redo_maxdiff), but for the printed Lz_rflx of that step: the forced failure comes
    after stage 2 has booked it (a solve that fails stops before)."""
    o = {'problem/star_ic_profile_amp': 1.0, 'problem/star_ic_profile_rho_thr': 1e-16,
         'time/nlim': 4, 'output2/dcycle': 4, 'output3/dcycle': 4,
         'meshblock/nx2': 4, 'mesh/layout_tile': 4,
         'time/dt_retry_force_cycle': 2, 'time/dt_retry_force_be': 'true'}
    out = dict(redo=0, redo_maxdiff=0.0)
    for stage, ranks in ((1, 1), (2, 1), (2, 2)):
        d = star_run(c, 'stage%d_np%d' % (stage, ranks),
                     dict(o, **{'time/dt_retry_force_stage': stage}), ranks=ranks)
        g = open(os.path.join(d, 'run.log')).read()
        out['redo'] += '(stage fallback 1)' in g and 'DT_RETRY' not in g
        if stage == 1:
            d1 = d
        else:
            out['redo_maxdiff'] = max(out['redo_maxdiff'], vett.compare_dirs(
                d1, d, skip=('Lz_rflx', 'Lz_rflx_in', 'Lz_rflx_ou'))[1])
    return out


def t_star_cs_ring(c):
    """the production RSG deck, reduced (inputs/stars/star3d_cs_small: cubed sphere,
    general EOS, well-balanced x1, fofc; 274 x 16 x 16 cells a panel),
    without its start-up relaxation: 2 cycles on 6 ranks and a restart to 3 on 6 and 3
    ranks: bitwise (maxdiff_r3).  The solver's and the hydro's scratch lies over the rays'
    intensities there (mem_arena), in another place for another number of blocks per rank:
    an entry read before its stage has written it shows up as a difference."""
    deck = os.path.abspath(os.path.join(HERE, '..', '..', 'inputs', 'stars',
                                        'star3d_cs_small.athinput'))
    o = {'time/nlim': 2, 'output2/dcycle': 3, 'output3/dcycle': 3, 'output5/dcycle': 2}
    s = c.on(c.star)
    for tag in ('leg', 'r6', 'r3'):
        os.makedirs(os.path.join(c.dir, tag), exist_ok=True)
        os.symlink(STAR_DATA, os.path.join(c.dir, tag, 'star3d_data'))
    # (HIP: more than 2 ranks per GPU stop without it)
    hw = {'GPU_MAX_HW_QUEUES': '2'}
    d = s.run(deck, 'leg', o, ranks=6, env_add=hw)
    rst = os.path.abspath(sorted(vett.glob_rst(d))[-1])
    r = {n: s.run('', 'r%d' % n, {'time/nlim': 3}, restart=rst, ranks=n, env_add=hw)
         for n in (6, 3)}
    c.join()
    for x in (d, *r.values()):   # (large)
        for p in vett.glob_rst(x):
            os.remove(p)
    log = [open(os.path.join(x, 'run.log')).read() for x in (d, r[6], r[3])]
    return dict(maxdiff_r3=vett.compare_dirs(r[6], r[3], last_only=True)[1],
                warnings=sum(vett.warnings(x) for x in log),
                arena=min(x.count('of solver and hydro scratch over') for x in log))


def t_star_conv_start(c):
    """the balanced start of a convective star: the RSG deck, reduced (star3d_cs_small), with
    star_ic_equil on.  Its envelope's convection carries up to .999 of L (it keeps its T
    gradient, one factor for its T is found from L), weak zones below and above it at most
    .03 (radiative equilibrium under their F_MLT).  push: the largest net push of a cell
    or a face at the end over g; L: the largest |L / L_in - 1| of a face.  (The T of every
    convective cell held, as it was: .8 g after a round and growing, or 9 % too bright.)"""
    deck = os.path.abspath(os.path.join(HERE, '..', '..', 'inputs', 'stars',
                                        'star3d_cs_small.athinput'))
    os.makedirs(os.path.join(c.dir, 's'), exist_ok=True)
    os.symlink(STAR_DATA, os.path.join(c.dir, 's', 'star3d_data'))
    o = {'time/nlim': 0, 'problem/star_ic_equil': 'true',
         'problem/star_ic_equil_last_march': 'true', 'problem/star_ic_equil_maxit': 60}
    d = c.on(c.star).run(deck, 's', o)
    log = open(os.path.join(d, 'run.log')).read()
    v = re.search(r'the push left: (\S+) g in the cell .*?, (\S+) g at the face', log)
    a = np.loadtxt(os.path.join(d, 'star_ic_equil.txt'))
    return dict(push=max(float(x) for x in v.groups()), rounds=int(a[-1, 0]),
                L=float(np.abs(a[a[:, 0] == a[-1, 0], 9] - 1.0).max()),
                warnings=vett.warnings(log))


def t_kinematic_visc(c):
    """viscosity in kinematic gas (rsolver = advect), <hydro> and <mhd>: inputs/hydro/
    viscosity (a jump of v_y, v_z that spreads) against the error function at 64 ... 256
    cells, L1 over the jump (err, order).  moving: the same at 64 cells with a density
    jump 1 : 2 advected at v_x = 1, time step halved three times at a fixed grid:
    orders_dt of v_y, and dvx, the largest change of v_x (it must stay 1).  Cartesian
    only: viscosity has no curvilinear form."""
    out, S = {}, []
    deck = os.path.abspath(os.path.join(HERE, '..', '..', 'inputs', 'hydro',
                                        'viscosity.athinput'))
    txt = re.sub(r'(?m)^#.*$', '', open(deck).read())
    bn = {'output1/file_type': 'bin', 'output1/data_format': None, 'output1/dt': 1.0e30,
          'output1/slice_x2': None, 'output1/slice_x3': None,
          'output1/bin_double': 'true'}
    for b in ('hydro', 'mhd'):
        dk = os.path.join(c.dir, b + '.athinput')
        open(dk, 'w').write(txt.replace('<hydro>', '<%s>' % b).replace(
            'hydro_w', b + '_w'))
        for n in (64, 128, 256):
            S.append((dk, '%s%d' % (b, n), dict(bn, **{
                'mesh/nx1': n, 'meshblock/nx1': n}), {}))
        for k in range(4):
            S.append((dk, '%s_dt%d' % (b, 2**k), dict(bn, **{
                'mesh/nx1': 64, 'meshblock/nx1': 64, 'problem/ul': 1.0,
                'problem/ur': 1.0, 'problem/dr': 2.0, 'mesh/ix1_bc': 'periodic',
                'mesh/ox1_bc': 'periodic', 'time/tlim': 0.25,
                'time/dt_fixed': 0.25/32/2**k}), {}))
    d = c.runs(S)
    for q, b in enumerate(('hydro', 'mhd')):
        w = [vett.last_bin(x, b + '_w') for x in d[7*q:7*q + 7]]
        e = []
        for x in w[:3]:
            v = x['vely'].ravel()
            r = (np.arange(v.size) + 0.5)/v.size - 0.5
            ex = -np.array([math.erf(y/math.sqrt(4.0e-3*x['time'])) for y in r])
            e.append(float(np.abs(v - ex).mean()))
        out['err_' + b] = e
        out['order_' + b] = [float(np.log2(a/z)) for a, z in zip(e, e[1:])]
        out['order_dt_' + b] = succ_orders([x['vely'] for x in w[3:]])[1]
        out['dvx_' + b] = float(max(np.abs(x['velx'] - 1.0).max() for x in w[3:]))
    return out


def t_mlt_carried(c):
    """problem/mlt_closure = adaptive: the convective luminosity that the closure takes off
    (kept in the restart file: the state at the start of the last step), against that of
    the double dump of the same state.  Heat carried beside the mean motion of the mass:
    <v_r h> - <rho v_r>/<rho> <h>, h = gas enthalpy + 4 E/3 + kinetic energy, volume means
    of a shell.  star_small with a strong seed, F_MLT/F = 0.1 below 1.8e12 cm, 12 steps.
    err: largest difference over the largest value; vol: the same with the volume mean of
    v_r for the mass's (light gas rises, dense gas sinks: it is not zero at rest)."""
    src = os.path.join(STAR_DATA, 'bsg_ic.txt')
    os.makedirs(c.dir, exist_ok=True)
    ic = os.path.join(c.dir, 'ic_mlt.txt')
    with open(ic, 'w') as fp:
        for ln in open(src):
            q = ln.split()
            if not ln.startswith('#'):
                q[-1] = '%.6e' % (0.1/(1.0 + np.exp((float(q[0]) - 1.8e12)/5.0e10)))
                ln = ' '.join(q) + '\n'
            fp.write(ln)
    d = star_run(c, 'run', {
        'problem/star_ic_file': ic, 'problem/mlt_flux_frozen': 'true',
        'problem/mlt_closure': 'adaptive', 'problem/mlt_ramp_start': -1,
        'problem/mlt_relax_time': 1.0e4,
        'problem/star_ic_profile': 'false', 'problem/star_ic_profile_seed_group': 'false',
        'problem/star_seed': 0.1, 'problem/star_seed_nk': 1, 'problem/star_seed_kmin': 1,
        'problem/star_seed_kmax': 1, 'problem/star_seed_rad': 'true', 'time/nlim': 12,
        'output2/dcycle': 1, 'output2/bin_double': 'true', 'output3/dcycle': 1,
        'output3/bin_double': 'true', 'mesh/nghost': 3,
        'output9/file_type': 'rst', 'output9/dcycle': 12})
    w, g = vett.read_bin(vett.bins(d, 'hydro_w')[11]), vett.read_bin(vett.bins(d, 'vet')[11])
    n, ng = w['_x1v'].size, 3
    nfc = n + 2*ng + 1
    b = open(vett.glob_rst(d)[-1], 'rb').read()
    p = b.rfind(np.array([nfc, 2], dtype=np.int32).tobytes()) + 8
    if p < 8:
        raise RuntimeError('no closure state in the restart file')
    x = np.frombuffer(b[p:p + 8*(3*nfc + 1)], dtype=np.float64)
    r, (th, ph) = np.asarray(w['_x1f'], dtype=float), (np.linspace(*q, 9) for q in (
        (np.pi/3.0, 2.0*np.pi/3.0), (0.0, np.pi/3.0)))   # (the deck's 8 x 8 cells)
    dc = (np.cos(th[:-1]) - np.cos(th[1:]))[None, :, None]
    om = float(dc.sum())*(ph[-1] - ph[0])

    def mean(y):
        return (y*dc).sum((0, 1))/(dc.sum()*y.shape[0])
    v, rho = w['velx'], w['dens']
    h = (5.0/3.0*w['eint'] + 4.0/3.0*g['vet_e'] +
         0.5*rho*(v**2 + w['vely']**2 + w['velz']**2))
    out = {'warnings': warn(d), 'dt': abs(x[0]/w['time'] - 1.0)}
    for k, u in (('err', mean(rho*v)/mean(rho)), ('vol', mean(v))):
        q = (mean(v*h) - u*mean(h))*0.5*(r[:-1]**2 + r[1:]**2)*om
        q = 0.5*(q[1:] + q[:-1])   # (the inner faces)
        z = x[nfc + 1 + ng + 1:][:n - 1]
        out[k] = float(np.abs(q - z).max()/np.abs(q).max())
    return out


def t_mlt_time(c):
    """problem/mlt_src_time: the time order of the MLT source under sdirk2.  The BSG
    column with F_MLT/F = 0.1 up to the inner wall: the deposit summed over the mesh is
    w(t) L_MLT(r_in), so the energy the solves add (star_drive_ledger [19]) over T is
    exactly L_MLT (T/2 + T_r/(2 pi) sin(pi T/T_r)) for the cosine ramp (T_r = 2 T).  err:
    relative error at 4, 8, 16 steps; order of the finest pair; order_start of the old
    form."""
    tend, src = 160.0, os.path.join(STAR_DATA, 'bsg_ic.txt')
    os.makedirs(c.dir, exist_ok=True)
    ic = os.path.join(c.dir, 'ic_mlt.txt')
    with open(ic, 'w') as fp:
        for ln in open(src):
            q = ln.split()
            if not ln.startswith('#'):
                q[-1] = '%.6e' % (0.1/(1.0 + np.exp((float(q[0]) - 1.8e12)/5.0e10)))
                ln = ' '.join(q) + '\n'
            fp.write(ln)
    out = {'warnings': 0}
    for a in ('stage', 'start'):
        err = []
        for n in (4, 8, 16):
            d = star_run(c, '%s_%d' % (a, n), {
                'problem/star_ic_file': ic, 'problem/mlt_flux_frozen': 'true',
                'problem/mlt_ramp_start': 0.0, 'problem/mlt_ramp_time': 2.0*tend,
                'problem/mlt_src_time': a, 'problem/star_drive_ledger': 'true',
                'time/dt_fixed': tend/n, 'time/nlim': n})
            lum = hst_col(os.path.join(d, 'bsg3d.user.hst'), 'P_esrc')[0]
            led = [float(x) for x in
                   open(os.path.join(d, 'bsg3d.stardrive.txt')).readlines()[-1].split()]
            t = led[1]
            e = lum*(0.5*t + tend/np.pi*np.sin(0.5*np.pi*t/tend))
            err.append(abs(led[18]/e - 1.0))
            out['warnings'] += warn(d)
        out['err' if a == 'stage' else 'err_start'] = err
        out['order' if a == 'stage' else 'order_start'] = float(np.log2(err[1]/err[2]))
    return out


def ref_cell_files(d, x, xs):
    """in directory d: an opacity table of one step (1 cm^2/g above the T of the step,
    0.01 below) and the BSG column with T (and e) down by a factor 1.3 from radius xs on;
    x: the radius that sets the step's T.  Returns (column, table)"""
    head = open(os.path.join(STAR_DATA, 'bsg_ic.txt')).read().splitlines()
    head = [ln for ln in head if ln.startswith('#')]
    q = np.loadtxt(os.path.join(STAR_DATA, 'bsg_ic.txt'))
    lt = np.log10(np.interp(x, q[:, 0], q[:, 5])/np.sqrt(1.3))
    # both sides of the step, a hundredth of the neighbours' spacing apart
    e = 1.0e-9*xs
    a = np.array([[np.interp(r, q[:, 0], q[:, n]) for n in range(q.shape[1])]
                  for r in (xs - e, xs + e)])
    q = np.vstack([q[q[:, 0] < xs - e], a, q[q[:, 0] > xs + e]])
    up = q[:, 0] > xs
    q[up, 2] /= 1.3
    q[up, 5] /= 1.3
    col = os.path.join(d, 'col_%.6e.txt' % xs)
    np.savetxt(col, q, fmt='%.12e', header='\n'.join(h[1:] for h in head), comments='#')
    tab = os.path.join(d, 'step_table.txt')
    t = 2.6 + 0.025*np.arange(217)
    with open(tab, 'w') as f:
        f.write('# 217 421 2.6 0.025 -21 0.05\n')
        np.savetxt(f, np.repeat(np.where(t > lt, 0.0, -2.0), 421), fmt='%.1f')
    return col, tab


def t_wb_ref_cell(c):
    """the stars' reference force inside one cell: it only shares the weight between the
    hydro (Phi_eff) and the radiation (a_ref), so the gas must not feel what it is.  Two
    starts whose cells are the same and whose reference column drops its opacity x 0.01 at
    a tenth or at four tenths of a cell above that cell's centre: a_ref, sampled at the
    centre, is the same too, the integral of kappa F/c over the cell is not.  d_*: largest
    difference of v_r over g t after 2 steps, of any cell; out: the cell is the first one
    above wb_rmax; in: it lies in the well-balanced window."""
    d = star_run(c, 'grid', {'time/nlim': 0, 'problem/star_grid_dump': 'true'})
    g = np.loadtxt(glob.glob(os.path.join(d, '*.x1grid.txt'))[0], max_rows=256)
    n = int(np.argmin(np.abs(g[:, 2] - 3.5e12)))
    xf, xv, dx = g[n, 1:4]
    out = {'warnings': 0}
    for tag, rw in (('out', xf), ('in', 4.231839e12)):
        v = []
        for s in (0.1, 0.4):
            col, tab = ref_cell_files(d, xv, xv + s*dx)
            r = star_run(c, '%s_%d' % (tag, 10*s), {
                'time/nlim': 2, 'output2/dcycle': 1, 'hydro/wb_rmax': '%.12e' % rw,
                'problem/star_ic_file': col, 'problem/star_opac_table': tab})
            out['warnings'] += warn(r)
            v.append(vett.last_bin(r, 'hydro_w'))
        gt = 2.6542488e27/v[0]['_x1v']**2*v[0]['time']
        out['d_' + tag] = float((np.abs(v[1]['velx'] - v[0]['velx'])/gt).max())
    return out


def t_wb_star(c):
    """the stars' well-balance mode (wellbalance_dynamic, wb_x1, force_reference =
    wb_level) on the unseeded BSG column, 20 cycles; largest
    velocities / c_s. prof: the start from the profile in the gravity of 0.99 M (point
    mass); in_vr, r < 2.4e12: the star out of balance by 1 % of g, so it is bounded from
    below; in_lat, r < 3.2e12 (merged and free cells): a symmetric star has no lateral velocity; rigid: merge_lat_mom = rigid, whose spurious
    lateral flow must show.  eq: the column of star_ic_file, gravity of its M(r), balanced
    on the code's own operators (star_ic_balance + star_ic_equil): the interior stays at
    rest.  The rounds converge from the wall outwards and never at the surface, where the
    march breaks down from round 8 on: 6 rounds, no march stopped (eq_stopped), the last
    round's residual / g at r < 2.4e12 (eq_res).  The column balance holds the force
    (star_ic_equil_accel = false; the fresh default holds the measured acceleration, made
    for the newton balance at the anchor, and its march stops here)."""
    eq = {'problem/star_ic_profile': 'false', 'problem/star_gm_column': 'true',
          'problem/star_ic_balance': 'true', 'problem/star_ic_balance_t': 'column',
          'problem/star_ic_balance_rmax': '3.6e12',
          'problem/star_ic_equil': 'true', 'problem/star_ic_equil_maxit': 6,
          'problem/star_ic_equil_last_march': 'true',
          'problem/star_ic_equil_accel': 'false'}
    out = {'warnings': 0}
    gm = {'problem/star_gm': 0.99*2.6542488e27}
    arms = (('prof', gm), ('rigid', dict(gm, **{'hydro/merge_lat_mom': 'rigid'})),
            ('eq', eq))
    for tag, d in [(tag, star_run(c, tag, dict(o, **{'problem/star_ic_profile_amp': 0.0})))
                   for tag, o in arms]:
        h = vett.last_bin(d, 'hydro_w')
        r, cs = h['_x1v'], np.sqrt((10.0/9.0)*h['eint']/h['dens'])
        vt = np.sqrt(h['vely']**2 + h['velz']**2)/cs
        out[tag + '_in_vr'] = float((np.abs(h['velx'])/cs)[:, :, r < 2.4e12].max())
        out[tag + '_in_lat'] = float(vt[:, :, r < 3.2e12].max())
        log = open(os.path.join(d, 'run.log')).read()
        out['warnings'] += vett.warnings(log)
    out['eq_stopped'] = log.count('the march stopped')
    q = np.loadtxt(os.path.join(d, 'star_ic_equil.txt'))
    out['eq_res'] = float(q[(q[:, 0] == q[-1, 0]) & (q[:, 2] < 2.4e12), 7:9].max())
    return out


# ---------------------------------------------------------------------------------------
# a stretched Cartesian x1 (mesh/use_grid_stretch_r on a Cartesian mesh, Mesh::cart_str1)

CSTR = {'mesh/use_grid_stretch_r': 'true', 'mesh/f_stretch_r': 1.0}
CSTR_DYN = {'hydro/wellbalance_static': 'false',
            'hydro/wellbalance_static_reconst': 'false',
            'hydro/wellbalance_dynamic': 'true', 'hydro/wb_x1': 'true',
            'hydro/wb_dirs': 'all',
            'hydro/wb_option': 'isothermal', 'rad_vet/force_reference': 'wb_level',
            'rad_vet/implicit_bc_x1min': 'flux', 'rad_vet/implicit_flux_x1min': 0.024}


def cstr_widths(m):
    """x1 cell widths of dump m (the coordinate record of a stretched grid)."""
    f = m['_x1f']
    return f[1:] - f[:-1]


def t_cart_stretch(c):
    """the stretched Cartesian x1 (rhse_cart f_stretch_r = 2, the bottom cells 7.4x finer
    than the top; else 1, 2.7x).
    wb: max v / c_s of the radiative envelope at rest, dynamic WB (wb_dirs = all, the flux
    F0 imposed at x1min), uniform (_u; _u_rows 4 MeshBlocks along x1), stretched (_s) and
    the static WB with eddington is off balance on the uniform grid too.
    mwb: the same under <mhd> (the curvilinear CT form, edge lengths and face areas), no
    field and an oblique 0.02 one (_field); mdivb: max |div B| of its dumps.
    wave / mwave: the radiating sound wave (wave_cart, 32 ... 256 cells) and the fast
    magnetosonic wave (mhd_wave, 16 ... 128; radiation decoupled, x = 1e-6, so E is not
    compared) on nested stretched grids: L1 of v_x, E (B_2) of the n run against the 2n
    run restricted (dx-weighted pairs), over the perturbation; order = log2 of the ratios.
    umbra / lit_err: t_shadow's measures with the ray closure, uniform and stretched.
    layout: the radiating wave_cart box, 2 MeshBlocks along x2 (layout_x2) or 2 x 2 along
    x1, x2 (layout_x1, layout_tile_x1 = 64) on 2 ranks against 1 (largest difference, 0;
    _u uniform).  restart: 20 straight vs 10 + 10 (0).
    dif: the Gaussian pulse of rad_diffusion (tau_cell 1e3 at 128) on 64 ... 512 stretched
    cells, self-convergence as above; L1_u / L1_s: 128 uniform / stretched against the
    exact Gaussian; dEr: drift of sum E dx (periodic, pure scatterer).  marshak:
    rad_marshak stretched 128 (_u uniform 128) against uniform 512, L1 of E over the fine
    one's.  wave_d*: the wave_cart box stretched (periodic, 40 cycles): drifts of the gas
    mass and of the gas + radiation energy; p_ledger: END and the radiation step's book
    (rad; the first cycle's face F from the cells is a rebase, p_ledger::Rebase) over the
    gross P."""
    out = {'warnings': 0}
    vm = lambda d: float(  # noqa: E731
        hst_col(os.path.join(d, 'rh.user.hst'), 'vcs_max').max())
    uni = {'mesh/use_grid_stretch_r': 'false'}
    # every independent run first, concurrently (c.runs); the restart pair after them
    S = []   # (deck, sub, over, kw)
    # wb: uniform, stretched; 4 MeshBlocks along x1 (the steady start's relaxed envelope
    # as the one-block run's); the ray closure
    wbs = (('u', dict(CSTR_DYN, **uni)), ('s', dict(CSTR_DYN)),
           ('u_rows', dict(CSTR_DYN, **uni, **{'meshblock/nx1': 12,
                                               'mesh/layout_tile_x1': 0})))
    # (the speeds pass their peak before t = 1.25, one sound crossing)
    half = {'time/tlim': 1.25}
    S += [('rhse_cart.athinput', 'wb_' + g, dict(o, **half), {}) for g, o in wbs]
    # <mhd>: the envelope (dynamic WB) without and with an oblique field; div B
    mdyn = dict({k.replace('hydro/', 'mhd/'): v for k, v in CSTR_DYN.items()}, **{
        'mesh/use_grid_stretch_r': 'true', 'mesh/f_stretch_r': 2.0,
        'output2/file_type': 'bin',
        'output2/variable': 'mhd_divb', 'output2/dt': 0.5, 'output2/bin_double': 'true'})
    fld = {'problem/rh_b%d' % q: 0.02 for q in (1, 2, 3)}
    mwbs = [(g + f, dict(mdyn, **gs, **fo)) for g, gs in (('u', uni), ('s', {}))
            for f, fo in (('', {}), ('_field', fld))]
    S += [('mhd_rhse_ct.athinput', 'mwb_' + g, dict(o, **half), {}) for g, o in mwbs]
    # linear waves on nested stretched grids: the radiating sound wave (wave_cart) and
    # the fast magnetosonic wave (mhd_wave), a quarter of a period: L1 of E_n against
    # the 2n run restricted
    waves = (('wave', 'wave_cart.athinput', (32, 64, 128, 256)),
             ('mwave', 'mhd_wave.athinput', (16, 32, 64, 128)))
    for tag, deck, ns in waves:
        for n in ns:
            if tag == 'mwave':
                o = mhd_wave_keys('fast', 1.0, 1.0e-6, 'x1', n)[0]
                tl = o['time/tlim']/4
                o.update({k: tl for k in ('time/tlim', 'output1/dt', 'output2/dt')})
            else:
                o = {'mesh/nx1': n, 'meshblock/nx1': n, 'time/tlim': 0.785403214273/4}
            S.append((deck, '%s%d' % (tag, n), dict(CSTR, **o), {}))
    # the ray closure on the stretched grid: the shadow of an opaque clump
    shs = (
        ('u', dict(uni)), ('s', dict(CSTR)))
    for g, gs in shs:
        gs['time/tlim'] = 5.0e-11   # (1.5 times light's way through the box)
        S += [('rad_shadow.athinput', 'sh_' + g, gs, {}),
              ('rad_shadow.athinput', 'shn_' + g, dict(gs,
                                                       **{'problem/shadow_ratio': 1.0}),
               {})]
    # (6 cycles of 8 fixed x1 passes: a layout difference shows at once; 20 x 64 passes
    # took over an hour on a loaded node)
    lay = dict(CSTR, **{'time/nlim': 6, 'time/tlim': 1e30, 'output2/dcycle': 6,
                        'output1/dcycle': 6, 'mesh/nx2': 8, 'meshblock/nx2': 8,
                        'mesh/layout_tile_x1': 64})
    lays = (('x2', {'meshblock/nx2': 4}),
            ('x1', {'meshblock/nx1': 64, 'meshblock/nx2': 4}))
    for g, gs in (('', {}), ('_u', uni)):
        S.append(('wave_cart.athinput', 'lay1' + g, dict(lay, **gs), {}))
        S += [('wave_cart.athinput', 'lay_%s%s' % (t, g), dict(lay, **gs, **o),
               {'ranks': 2}) for t, o in lays]
    # diffusion: self-convergence on nested stretched grids
    tc, n0 = 1e3, 128
    D = 1.0/(3.0*tc*n0)
    t = 5e-4/(2.0*D)
    dif = dict(CSTR, **{'rad_vet/kappa_s': tc*n0, 'time/tlim': t, 'time/dt_fixed': t/100})
    S += [('rad_diffusion.athinput', 'dif%d' % n,
           dict(dif, **{'mesh/nx1': n, 'meshblock/nx1': n}), {}) for n in (64, 128, 256,
                                                                           512)]
    S += [('rad_diffusion.athinput', 'ex_' + g, dict(dif, **gs), {})
          for g, gs in (('u', uni), ('s', {}))]
    # Marshak: stretched against a fine uniform run
    mws = (
        ('f', dict(uni, **{'mesh/nx1': 512, 'meshblock/nx1': 512})), ('u', uni), ('s',
                                                                                  {}))
    S += [('rad_marshak.athinput', 'mw_' + g, dict(CSTR, **gs), {}) for g, gs in mws]
    # conservation on the radiating periodic box
    wv = dict(CSTR, **{'time/nlim': 40, 'time/tlim': 1e30, 'output3/file_type': 'bin',
                       'output3/variable': 'hydro_u', 'output3/dcycle': 40,
                       'output3/bin_double': 'true', 'output1/dcycle': 40,
                       'hydro/p_ledger': 'true'})
    S.append(('wave_cart.athinput', 'wave', wv, {}))
    R = dict(zip([s[1] for s in S], c.runs(S, at_once=8)))
    for g, _ in wbs:
        out['warnings'] += warn(R['wb_' + g])
        out['vmax_' + g] = vm(R['wb_' + g])
    for g, _ in mwbs:
        d = R['mwb_' + g]
        out['warnings'] += warn(d)
        out['mvmax_' + g] = vm(d)
        out['mdivb_' + g] = divb_max(d)
    for tag, deck, ns in waves:
        F = {}
        for n in ns:
            d = R['%s%d' % (tag, n)]
            out['warnings'] += warn(d)
            w = vett.last_bin(d, 'mhd_w_bcc' if tag == 'mwave' else 'hydro_w')
            F[n] = (cstr_widths(w), [x1prof(w, 'velx')] + ([x1prof(w, 'bcc2')] if
                    tag == 'mwave' else [x1prof(vett.last_bin(d, 'vet'), 'vet_e')]))
        e = []
        for n in ns[:3]:
            W, Wf = F[n][0], F[2*n][0]
            e.append(max(float((np.abs(a - (b*Wf).reshape(-1, 2).sum(axis=1)/W)*W).sum() /
                               (np.abs(a - a.mean())*W).sum())
                         for a, b in zip(F[n][1], F[2*n][1])))
        out[tag + '_L1'] = e
        out[tag + '_order'] = [float(np.log2(e[q]/e[q + 1])) for q in range(2)]
    out['mwave_order_fine'] = out['mwave_order'][-1]   # (16 cells: pre-asymptotic)
    for g, _ in shs:
        a, b = R['sh_' + g], R['shn_' + g]
        out['warnings'] += warn(a) + warn(b)
        ma = vett.last_bin(a, 'vet')
        x = ma['_x1v'] if g == 's' else vett.cell_centres(a)[0]
        um, lit = shadow_cells(x, vett.cell_centres(a)[1])
        ea, eb = ma['vet_e'][0], vett.last_bin(b, 'vet')['vet_e'][0]
        out['umbra_' + g] = float(ea[um].sum()/eb[um].sum())
        out['lit_err_' + g] = float(np.abs(ea[lit]/eb[lit] - 1.0).max())
    for g in ('', '_u'):
        for tl, _ in lays:
            out['layout_%s%s' % (tl, g)] = vett.compare_dirs(R['lay1' + g],
                                                             R['lay_%s%s' % (tl, g)])[1]
    out['restart_maxdiff'] = restart_pair(c, 'wave_cart.athinput', 20, 10, lay)['maxdiff']
    E, W = {}, {}
    for n in (64, 128, 256, 512):
        d = R['dif%d' % n]
        out['warnings'] += warn(d)
        m0, m1 = vett.read_bin(vett.bins(d, 'vet')[0]), vett.last_bin(d, 'vet')
        E[n], W[n] = x1prof(m1, 'vet_e'), cstr_widths(m1)
        if n == n0:
            e0 = x1prof(m0, 'vet_e')
            out['dEr'] = float(abs((E[n]*W[n]).sum()/(e0*W[n]).sum() - 1.0))
            xs = m1['_x1v']
    l1 = []
    for n in (64, 128, 256):
        r = (E[2*n]*W[2*n]).reshape(-1, 2).sum(axis=1)/W[n]
        l1.append(float((np.abs(E[n] - r)*W[n]).sum()/((E[n] - 1e-3)*W[n]).sum()))
    out['dif_L1'] = l1
    out['dif_order'] = [float(np.log2(l1[q]/l1[q + 1])) for q in range(2)]
    s2 = 0.05**2 + 4.0*D*t
    for g in ('u', 's'):
        d = R['ex_' + g]
        m1 = vett.last_bin(d, 'vet')
        x = xs if g == 's' else vett.cell_centres(d)[0]
        w = cstr_widths(m1) if g == 's' else np.full(len(x), 1.0/len(x))
        ex = (0.05**2/s2)**0.5*np.exp(-(x - 0.5)**2/s2)
        out['L1_' + g] = float((np.abs(x1prof(m1, 'vet_e') - 1e-3 - ex)*w).sum() /
                               (ex*w).sum())
    mw = {}
    for g, _ in mws:
        d = R['mw_' + g]
        out['warnings'] += warn(d)
        m1 = vett.last_bin(d, 'vet')
        mw[g] = (m1['_x1v'] if g == 's' else vett.cell_centres(d)[0], x1prof(m1, 'vet_e'))
    for g in ('s', 'u'):
        ef = np.interp(mw[g][0], *mw['f'])
        k = 'marshak_L1' + ('' if g == 's' else '_u')
        out[k] = float(np.abs(mw[g][1] - ef).sum()/np.abs(ef).sum())
    d = R['wave']
    L = pledger(d)
    pb = lambda q, k: float(np.abs(q[k]*q['dt'][0]).max()/q['gross'][0])  # noqa: E731
    out['wave_dP_END'] = max(pb(q, 'END') for q in L)   # (gas + radiation P, its books
    out['wave_dP_rad'] = max(pb(q, 'rad') for q in L)   # over the gross sum V |p|)
    out['warnings'] += warn(d)
    hu, rv = vett.bins(d, 'hydro_u'), vett.bins(d, 'vet')
    tot = []
    for fu, fr in ((hu[0], rv[0]), (hu[-1], rv[-1])):
        u, r = vett.read_bin(fu), vett.read_bin(fr)
        w = cstr_widths(u)
        tot.append(((x1prof(u, 'dens')*w).sum(),
                    ((x1prof(u, 'ener') + x1prof(r, 'vet_e'))*w).sum()))
    out['wave_dM'] = float(abs(tot[1][0]/tot[0][0] - 1.0))
    out['wave_dE'] = float(abs(tot[1][1]/tot[0][1] - 1.0))
    return out


# run only when --only names them: they judge nothing.  flux_breakout_ref, _ref1k (51 min on an
# H200, one run) compute a reference: run _ref1k for a new breakout reference, or after a change
# to the transport, the solver or the force that the breakout test sees.  The others print
# tables: qclump_, tclump: geo_clump_cart, _sp again, whole and one opacity at a time; ttimew0: a part
# of geo_time_w_sp; tstop20, tstols, tstols2: star_stop with more steps, other solver
# tolerances; tgraze5: geo_graze_spw's clump at two other opacities
ON_DEMAND = ('flux_breakout_ref', 'flux_breakout_ref1k', 'qclump_cart', 'qclump_sp', 'tclump0',
             'tclump1', 'tclump2', 'tclump3', 'ttimew0', 'tstop20', 'tstols', 'tstols2', 'tgraze5')

TESTS = [  # name, function, in --quick
    ('conservation_sp', t_conservation_sp, True),
    ('conservation_cs', t_conservation_cs, True),
    ('layer_lz', t_layer_lz, False),
    ('layer_sc6', t_layer_sc6, False),
    ('layer_phi', t_layer_phi, False),
    ('bath_thin', t_bath_thin, False),
    ('conservation_lz', t_conservation_lz, False),
    ('floorcap_spin', t_floorcap_spin, False),
    ('mpi_ranks', t_mpi_ranks, False),
    ('floor_dt', t_floor_dt, False),
    ('merge_lat', t_merge_lat, False),
    ('restart_sp', t_restart_sp, True),
    ('restart_cs', t_restart_cs, False),
    ('restart_first', t_restart_first, False),
    ('dt_retry', t_dt_retry, True),
    ('dt_retry_rst', t_dt_retry_rst, False),
    ('layout_tile', t_layout_tile, True),
    ('layer_rays', t_layer_rays, False),
    ('layer_restart', t_layer_restart, False),
    ('layer_spin', t_layer_spin, False),
    ('ray_start', t_ray_start, False),
    ('layer_face', t_layer_face, False),
    ('layer_limits', t_layer_limits, False),
    ('advect_face', t_advect_face, False),
    ('advect_face_cs', t_advect_face_cs, False),
    ('x1_step', t_x1_step, False),
    ('advect_face_mhd', t_advect_face_mhd, False),
    ('advect_face_all', t_advect_face_all, False),
    ('x1_force', t_x1_force, False),
    ('lat_force', t_lat_force, False),
    ('lat_dark', t_lat_dark, False),
    ('lat_force_cs', t_lat_force_cs, False),
    ('ray_mirror', t_ray_mirror, False),
    ('x1_blocks_sp', t_x1_blocks_sp, False),
    ('x1_blocks_cs', t_x1_blocks_cs, False),
    ('x1_blocks_cart', t_x1_blocks_cart, False),
    ('x1_blocks_star', t_x1_blocks_star, False),
    ('hst_ranks', t_hst_ranks, False),
    ('layout_cs', t_layout_cs, True),
    ('rot_restart', t_rot_restart, True),
    ('restart_packed', t_restart_packed, False),
    ('fofc_layout_cs', t_fofc_layout_cs, True),
    ('order_time', t_order_time_fine, True),
    ('order_time_cells', t_order_time_cells, True),
    ('lc_store', t_lc_store, True),
    ('lc_edges', t_lc_edges, True),
    ('lc_numbers', t_lc_numbers, True),
    *(('closure_%s_%s' % (cl, w), functools.partial(t_closure, cl=cl, which=w), False)
      for cl in ('m1', 'fld') for w in CLOSURE_SETS),
    ('order_time_mixed', t_order_time_mixed, False),
    ('order_time_mid', t_order_time_mid, False),
    ('order_time_start', t_order_time_start, False),
    ('order_time_wave_cs', t_order_time_wave_cs, False),
    ('order_fref', t_order_fref, True),
    ('order_time_w', t_order_time_w, False),
    ('order_thick', t_order_thick, False),
    ('order_space_mid', t_order_space_mid, False),
    ('order_thin_shell', t_order_thin_shell, False),
    ('steady_dt', t_steady_dt, True),
    ('start_given', t_start_given, True),
    ('order_steady_per', t_order_steady_per, False),
    ('order_steady', t_order_steady, False),
    ('rst_fail', t_rst_fail, True),
    ('rot_bath_rst', t_rot_bath_rst, False),
    ('order_stiff', t_order_stiff, False),
    ('order_space', t_order_space, False),
    ('acc_long_step', t_acc_long_step, False),
    ('order_mhd', t_order_mhd, False),
    ('mhd_joule', t_mhd_joule, False),
    ('nlte_eps1e-1', t_nlte_eps1e_1, True),
    ('nlte_eps1e-4', t_nlte_eps1e_4, False),
    ('thermal_eq', t_thermal_eq, False),
    ('mhd_equil', t_mhd_equil, True),
    ('mhd_cs_metric', t_mhd_cs_metric, True),
    ('mhd_cs_turn', t_mhd_cs_turn, True),
    ('mhd_layout', t_mhd_layout, True),
    ('mhd_wrap', t_mhd_wrap, True),
    ('mhd_geneos', t_mhd_geneos, False),
    ('mhd_radwave_sc', t_mhd_radwave_sc, False),
    ('mhd_wb', t_mhd_wb, False),
    ('mhd_vet', t_mhd_vet, False),
    ('mhd_rkg', t_mhd_rkg, False),
    ('wb_sp', t_wb_sp, True),
    ('wb_cs', t_wb_cs, False),
    ('wb_ext', t_wb_ext, False),
    ('shell_force_cs', t_shell_force_cs, False),
    ('seam_flux_cs', t_seam_flux_cs, True),
    ('rot_equil_cs', t_rot_equil_cs, True),
    ('bath_uniform', t_bath_uniform, True),
    ('open_end_sp', t_open_end_sp, True),
    ('end_moving', t_end_moving, True),
    ('end_moving_x2', t_end_moving_x2, True),
    ('wall_moving', t_wall_moving, True),
    ('lit_wall', t_lit_wall, True),
    ('lc_equator', t_lc_equator, True),
    ('star_dilution', t_star_dilution, True),
    ('ray_foot_layers', t_ray_foot_layers, True),
    ('ray_foot_cut', t_ray_foot_cut, True),
    ('ray_cut_start', t_ray_cut_start, True),
    ('ray_retry', t_ray_retry, False),
    ('ray_cut_restart', t_ray_cut_restart, True),
    ('order_ray_cut', t_order_ray_cut, True),
    ('lc_room', t_lc_room, False),
    ('init_flux_cs', t_init_flux_cs, True),
    ('thin_share_moving', t_thin_share_moving, True),
    ('momentum_box', t_momentum_box, True),
    ('p_ledger', t_p_ledger, True),
    ('conservation_lean', t_conservation_lean, True),
    ('radwave', t_radwave, False),
    ('wedge_sym', t_wedge_sym, True),
    ('large_step', t_large_step, True),
    ('floor_pay', t_floor_pay, True),
    ('floor_momentum', t_floor_momentum, True),
    ('ceiling_metric', t_ceiling_metric, True),
    ('mhd_floors', t_mhd_floors, True),
    ('dfl_cs_mhd', t_dfl_cs_mhd, True),
    ('inf_reject', t_inf_reject, False),
    ('stall_retry', t_stall_retry, True),
    ('fast_end', t_fast_end, True),
    ('cmdline_keys', t_cmdline_keys, True),
    ('key_fatal', t_key_fatal, True),
    ('restart_keys', t_restart_keys, True),
    ('star_smoke', t_star_smoke, False),
    ('star_walk', t_star_walk, False),
    ('star_stop', t_star_stop, False),
    ('star_noscat', t_star_noscat, False),
    ('star_wave', t_star_wave, False),
    ('flux_cone', t_flux_cone, False),
    ('profile_seed', t_profile_seed, False),
    ('state_reject', t_state_reject, False),
    ('star_cs_ring', t_star_cs_ring, False),
    ('star_conv_start', t_star_conv_start, False),
    ('wb_star', t_wb_star, False),
    ('wb_ref_cell', t_wb_ref_cell, True),
    ('order_star_column', t_order_star_column, False),
    ('kinematic_visc', t_kinematic_visc, False),
    ('order_star_column_cs', lambda c: t_order_star_column(c, 'cs'), False),
    ('mlt_carried', t_mlt_carried, True),
    ('mlt_time', t_mlt_time, False),
    ('idort_beams', t_idort_beams, False),
    ('idort_beams_mb', t_idort_beams_mb, False),
    ('layer_beams', t_layer_beams, False),
    ('idort_shadow', t_idort_shadow, True),
    ('idort_shadow_gl', t_idort_shadow_gl, True),
    ('idort_cylinder', t_idort_cylinder, False),
    ('lc_dark', t_lc_dark, False),
    ('lc_dark_lay', t_lc_dark_lay, False),
    ('idort_thermal_eq2', t_idort_thermal_eq2, False),
    ('line_uniform', t_line_uniform, False),
    ('x1_ends', t_x1_ends, False),
    # classic radiation tests
    ('diffusion', t_diffusion, True),
    ('radshock', t_radshock, False),
    ('radshock_m5', t_radshock_m5, False),
    ('marshak', t_marshak, False),
    ('advect_uniform', t_advect_uniform, True),
    ('axis_exchange', t_axis_exchange, True),
    ('cart_stretch', t_cart_stretch, False),
    ('advect_pulse', t_advect_pulse, False),
    ('shadow', t_shadow, False),
    ('tstop20', t_star_stop_n, False),
    ('tstols', t_star_tols, False),
    ('tstols2', functools.partial(t_star_tols, tols=(1e-7, 1e-8, 1e-9, 3e-12), nlim=20),
     False),
    ('star_patch', t_star_patch, True),
    ('tgraze5', functools.partial(geotests.graze, g='spw', ndir=60,
                                  runs=(('_e4', 1.0e4, 0.5), ('_e5', 1.0e5, 0.5))), False),
    ('ttimew0', functools.partial(geotests.time_w, g='sp', ms=(64, 128, 256), hold='w0'),
     False)] + [
    ('tclump%d' % n, functools.partial(geotests.clump, g='sp', taus=(t,)),
     False) for n, t in enumerate((0.5, 1.0, 2.0, 20.0))
] + [
    ('qclump_' + g, functools.partial(geotests.clump, g=g), False)
    for g in ('cart', 'sp')] + [
    ('geo_%s_%s' % (n, g), functools.partial(f, g=g), False) for n, f in (
        ('clump', geotests.clump), ('time', geotests.time_order),
        ('shadow', geotests.shadow), ('graze', geotests.graze), ('crossing', geotests.crossing),
        ('pulse', geotests.pulse), ('thick', geotests.thick_order),
        ('time_w', geotests.time_w), ('steady', geotests.steady))
    for g in ('cart', 'sp', 'cs')] + [
    ('geo_ranks_own', geotests.ranks_own, True),
    ('cross_stall_sp', functools.partial(geotests.cross_stall, g='spf'), True),
    ('cross_stall_cs', functools.partial(geotests.cross_stall, g='cs'), True),
    ('geo_turn_cs', geotests.turn, False),
    ('geo_light_cart', functools.partial(geotests.light_out, g='cart'), False),
    ('geo_light_sp', functools.partial(geotests.light_out, g='sp'), False),
    ('geo_light_cs', functools.partial(geotests.light_out, g='cs'), False),
    ('geo_diffusion_cart', geotests.diffusion_cart, False),
    ('geo_diffusion_exp', geotests.diffusion_exp, False),
    ('advect_contact', geotests.advect_contact, False),
    ('geo_front_sp', geotests.front_sp, False),
    ('geo_pulse_wedge', geotests.pulse_wedge, False),
    ('geo_pulse_cut', geotests.pulse_cut, False),
    ('flux_trans', geotests.flux_trans, False),
    ('flux_trans_fine', functools.partial(geotests.flux_trans, n=192), False),
    ('flux_advect', geotests.flux_advect, False),
    ('flux_pulse', geotests.flux_pulse, False),
    ('moving_drag', geotests.moving_drag, False),
    ('moving_drag_sp', functools.partial(geotests.moving_drag_shell, g='sp'), False),
    ('moving_drag_cs', functools.partial(geotests.moving_drag_shell, g='cs'), False),
    ('flux_heat', geotests.flux_heat, False),
    ('lc_leaves', geotests.lc_leaves, True),
    ('lc_own', geotests.lc_own, True),
    ('lc_own_cs', functools.partial(geotests.lc_own, g='cs'), True),
    ('lc_ranks_sp', functools.partial(geotests.lc_ranks, g='sp'), True),
    ('lc_ranks_cs', functools.partial(geotests.lc_ranks, g='cs'), True),
    ('flux_edge', geotests.flux_edge, False),
    ('flux_edge_short', geotests.flux_edge_short, False),
    ('flux_flash', geotests.flux_flash, False),
    ('flux_breakout', geotests.flux_breakout, False),
    ('star_spots', geotests.star_spots, False),
    ('star_spots_b', functools.partial(geotests.star_spots, draw=1), False),
    ('star_spots_h', functools.partial(geotests.star_spots, draw=2), False),
    ('star_spots_hb', functools.partial(geotests.star_spots, draw=3), False),
    ('cloudy_slab', geotests.cloudy_slab, False),
    ('flux_breakout_ref', geotests.breakout_ref, False),
    ('flux_breakout_ref1k', functools.partial(geotests.breakout_ref, n=1024, cells=1), False),
    ('geo_doppler_sp', geotests.doppler_sp, False),
    ('geo_x1_sp', geotests.x1, True),
    ('geo_layer_sp', geotests.layer, True),
    ('geo_layer_cs', functools.partial(geotests.layer, g='cs'), False),
    ('geo_layer_cart', functools.partial(geotests.layer, g='cart'), False),
    ('geo_exactlay_sp', functools.partial(geotests.exact, g='sp', lay=True), False),
    ('geo_exactlay_cs', functools.partial(geotests.exact, g='cs', lay=True), False),
    ('geo_shadow_spw', functools.partial(geotests.shadow, g='spw'), False),
    ('geo_pole_spf', geotests.pole, False),
    ('geo_graze_spw', functools.partial(geotests.graze, g='spw'), False),
    ('geo_shadow_spt', functools.partial(geotests.shadow, g='spt', n=32, steps=32), False),
    ('geo_graze_spt', functools.partial(geotests.graze, g='spt', n=32, steps=64), False),
    ('qclump_spt', functools.partial(geotests.clump, g='spt', n=32,
                                     steps=32), False),
    ('geo_wall_spt', functools.partial(geotests.wall, g='spt'), False),
    ('lc_edge_sp', geotests.lc_edge, False)] + [
    ('geo_poison_' + g, functools.partial(geotests.poison, g=g), True)
    for g in ('cart', 'sp', 'cs', 'lay')] + [
    ('geo_noise_' + g, functools.partial(geotests.noise, g=g, n=n), False)
    for g, n in (('sp', 64), ('cs', 32))] + [
    ('geo_%s_%s' % (n, g), functools.partial(f, g=g), False) for n, f in (
        ('exact', geotests.exact), ('wall', geotests.wall), ('bits', geotests.bits),
        ('ranks', geotests.ranks)) for g in ('cart', 'sp', 'spf', 'cs')
    if (n, g) != ('exact', 'cart')
] + [('star_face_light', t_star_face_light, True)] + [
    ('star_layer_' + g, functools.partial(t_star_layer, g=g), False)
    for g in ('sp', 'cs')]


# the value of a result whose part of the test this run left out: its limits are not judged
# and the row's word is PART, not PASS
SKIPPED = 'SKIPPED'


def check(name, res, ref):
    """PASS / FAIL of a test's measured values against its criteria in references.json:
    {"max": {k: bound}, "min": {k: bound}, "equal": {k: value},
     "near": {k: [reference, relative tolerance]}}; "open" (still_open) is a bound of
    "min" that is not met yet: no FAIL, but a line of its own; "min_if_reported": a bound of
    "min" on a value the test reports only in some runs (none when absent),
    "max_if_reported" the same for "max" (not_judged names them); "max_float", "min_float"
    replace bounds of "max", "min" in a build that stores the rays as float (their
    round-off);
    list-valued results are checked element by element, or by their last element only
    with "last": true ("near" always takes the last element: the finest level of a
    ladder).
    "known": {k: [wanted, present]}: a bound of "max" or "min" that the scheme does not
    reach, with its cause in "_known_k"; "max" / "min" keep the wanted bound, and the test
    fails if the value is more than KNOWN_TOL worse than the present one.  known_limit
    names these: such a test prints KNOWN, not PASS."""
    ref = with_known(ref)
    ref = {s: {k: b for k, b in v.items() if not is_skipped(res.get(k))}
           if isinstance(v, dict) else v for s, v in ref.items()}
    bad = []
    for k, b in ref.get('max', {}).items():
        v = np.atleast_1d(res[k])
        if ref.get('last'):
            v = v[-1:]
        if not np.all(v <= b):
            bad.append('%s %s > %g' % (k, fmt(res[k]), b))
    for k, b in ref.get('min', {}).items():
        v = np.atleast_1d(res[k])
        if ref.get('last'):
            v = v[-1:]
        if not np.all(v >= b):
            bad.append('%s %s < %g' % (k, fmt(res[k]), b))
    for k, b in ref.get('min_if_reported', {}).items():
        if k in res and not np.all(np.atleast_1d(res[k]) >= b):
            bad.append('%s %s < %g' % (k, fmt(res[k]), b))
    for k, b in ref.get('max_if_reported', {}).items():
        if k in res and not np.all(np.atleast_1d(res[k]) <= b):
            bad.append('%s %s > %g' % (k, fmt(res[k]), b))
    for k, b in ref.get('equal', {}).items():
        if res[k] != b:
            bad.append('%s %s != %s' % (k, fmt(res[k]), b))
    for k, (r, tol) in ref.get('near', {}).items():
        v = np.atleast_1d(res[k])[-1]
        if not abs(v - r) <= tol*abs(r):
            bad.append('%s %s not within %g of %g' % (k, fmt(res[k]), tol, r))
    return bad


def is_skipped(v):
    return isinstance(v, str) and v == SKIPPED


def not_judged(res, ref):
    """the limits that were not judged: of parts left out, of values not reported"""
    return sorted({k for s, v in ref.items() if s in ('max', 'min', 'equal', 'near') or
                   s.endswith('_if_reported') for k in v
                   if is_skipped(res.get(k)) or (s.endswith('_if_reported') and k not in res)})


KNOWN_TOL = 0.05


def with_known(ref):
    """the criteria with the present value + KNOWN_TOL in place of each wanted bound that
    is a known limit"""
    ref = dict(ref)
    for k, (want, now) in ref.get('known', {}).items():
        q = 'max' if now > want else 'min'
        if ref.get(q, {}).get(k) != want:
            raise ValueError('known limit of %s: %g is not its bound in "%s"' % (k, want, q))
        ref[q] = dict(ref[q], **{k: now*(1 + KNOWN_TOL if q == 'max' else 1 - KNOWN_TOL)})
    return ref


def known_limit(res, ref):
    """a line for each wanted bound of "known" that is not met (check has seen that it is
    no worse than the present value + KNOWN_TOL)"""
    out = []
    for k, (want, now) in ref.get('known', {}).items():
        up = now > want
        if k not in res or is_skipped(res[k]):
            continue
        v = np.atleast_1d(res[k])[-1 if ref.get('last') else slice(None)]
        if not np.all(v <= want if up else v >= want):
            out.append('%s %s, wanted %s %g, known %g: %s' % (
                k, fmt(res[k]), '<=' if up else '>=', want, now, ref['_known_' + k]))
    return out


def still_open(res, ref):
    """a line for each bound of "open" {k: bound}: what the scheme must reach (every
    element >= bound) and does not yet; when it does, the bound belongs in "min"."""
    return ['%s %s, bound %g: %s' % (
        k, fmt(res[k]), b, 'MET, move it to "min"' if np.all(np.atleast_1d(res[k]) >= b)
        else 'not met yet') for k, b in ref.get('open', {}).items()
        if k in res and not is_skipped(res[k])]


def fmt(v):
    if isinstance(v, (list, tuple)):
        return '[' + ' '.join(fmt(x) for x in v) + ']'
    if isinstance(v, float):
        return '%.3g' % v
    return str(v)


def one(a, name, fn):
    t0 = time.time()
    c = Ctx(a, name)
    try:
        res = fn(c)
        c.join()
        res = pool.settle(res)
        ref = c.ref
        if ref and a.ray_float:   # (none stay none: an empty "max" passes every value)
            ref = dict(ref, **{q: dict(ref.get(q, {}), **ref.get(q + '_float', {}))
                               for q in ('max', 'min')})
        bad = check(name, res, ref) if ref else ['no reference in references.json']
    except Exception as e:  # a failed run is a FAIL with its reason
        res, bad = {}, ['ERROR %s' % e]
        for r in c.pend:
            r.t.join()
    # (which ray solver the runs really used: a pass where no run did is no score of it)
    logs = [open(os.path.join(q, 'run.log'), errors='replace').read()
            for q, _, fs in os.walk(c.top) if 'run.log' in fs]
    # (and the line sets they took: strata x azimuths from the base / tangent azimuths, families,
    # how often)
    sets = [m for x in logs for m in re.findall(
        r'ray_lc: (\d+ x \d+) lines from the base, (\d+ azimuths a family of tangents '
        r'\(\d+) families', x)[:1]]
    if sets:
        print('LINES %-16s %s' % (name, ', '.join('%s/%s x%d' % (q[0], re.sub(r'\D+', ' ', q[1]), sets.count(q))
                                                 for q in sorted(set(sets)))))
    print('WIRE %-16s %d runs, lines %d, walk %d' % (name, len(logs), *[
        sum(1 for x in logs if re.search(w, x)) for w in (
            r'<rad_vet> ray_lc: \d+ x \d+ lines', r'rad_vet/ray_fvc [a-z]+:')]), flush=True)
    if not bad and not (a.keep or os.environ.get('VET_KEEP')):
        shutil.rmtree(c.top, ignore_errors=True)
    return name, res, bad, time.time() - t0


def built_with(a, rx):
    """the binary's own report of its build (athena -c) has a line that matches rx."""
    txt = vett.run([os.path.abspath(a.exe)], os.path.join(
        a.workdir, 'mpi_check'), ['-c'])[2]
    return re.search(rx, txt) is not None


def has_mpi(a):
    """the binary is an MPI build and the launcher is there."""
    return (shutil.which(a.mpirun.split()[0]) is not None and
            built_with(a, r'MPI parallelism:\s*ON'))


def run_pool(a, fns, tell):
    """every run of the tests fns side by side in this machine's places (pool.py)"""
    m = (a.pool + ':::').split(':')
    cards = [int(x) for x in m[1].split(',') if x]
    walls = {k: v['wall'] for k, v in json.load(open(os.path.join(
        HERE, 'ref', 'test_sizes.json'))).items()}
    walls.update(pool.chains(*a.pool_times.split(',')))
    order = sorted(fns, key=lambda n: -walls.get(n, 1e9))
    pool.serve(pool.Tests(order, a.queue), lambda n: one(a, n, fns[n]), tell, cards,
               int(m[2] or 4), int(m[0]), 1 if cards else a.threads, walls,
               open(a.pool_log, 'w') if a.pool_log else None, a.workdir,
               pool.shared(*a.pool_times.split(',')), int(m[3] or 0),
               [x for x in a.pool_locks.split(',') if x])


def main():
    p = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    p.add_argument('--exe', required=True, help='the athena binary (CPU build)')
    p.add_argument('--star-exe', default='', help='a binary built with -D '
                                                  'PROBLEM=star_vet '
                   '(the star tests; without it they are skipped)')
    p.add_argument('--quick', action='store_true', help='the short subset')
    p.add_argument('--jobs', type=int, default=max(1, (os.cpu_count() or 4)//4),
                   help='tests run at the same time')
    p.add_argument('--threads', type=int, default=4, help='OpenMP threads per run')
    p.add_argument('--only', default='', help='comma-separated test names')
    p.add_argument('--workdir', default='vet_clean_runs', help='where the runs go')
    p.add_argument('--mpirun', default='mpirun', help='MPI launcher (multi-rank tests)')
    p.add_argument('--keep', action='store_true',
                   help='keep the run directories of passes')
    p.add_argument('--record', default='', help='write the measured values to this JSON')
    p.add_argument('--keys', default='', help="extra overrides of every run, e.g. "
                   "'rad_vet/solver_tol=1e-9 hydro/rad_signal_speed_diff=true'")
    p.add_argument('--pool', default='', metavar='CORES[:CARD,CARD..[:N[:S]]]',
                   help='all runs of all tests side by side: on so many cores, on these '
                   'cards with at most N (4) programs each, at most S of them before their first '
                   'cycle (0: no limit); --jobs has no meaning then')
    p.add_argument('--pool-locks', default='', help='--pool: lock files, FILE,CARD=FILE..: '
                   'nothing starts (on that card) while somebody holds one alone (a timing)')
    p.add_argument('--queue', default='', help='--pool: a file of test names, longest first, '
                   'that several machines take their tests from')
    p.add_argument('--pool-times', default='', help='--pool: logs of earlier pools, '
                   'LOG,LOG..: what takes longest starts first')
    p.add_argument('--pool-log', default='', help='--pool: when each run asked, began, '
                   'ended')
    a = p.parse_args()
    sel = [t for t in TESTS if (not a.quick or t[2]) and
           (t[0] in a.only.split(',') if a.only else t[0] not in ON_DEMAND)]
    if not a.star_exe:
        for n in ('layer_spin', 'ray_start', 'advect_face', 'star_smoke', 'star_walk',
                  'star_wave', 'star_stop', 'star_noscat', 'star_patch', 'star_face_light',
                  'tstop20', 'tstols', 'x1_blocks_star',
                  'flux_cone', 'profile_seed', 'state_reject', 'star_cs_ring', 'star_conv_start',
                  'wb_star', 'wb_ref_cell', 'mlt_time', 'order_star_column',
                  'order_star_column_cs', 'star_layer_sp', 'star_layer_cs'):
            if any(t[0] == n for t in sel):
                print('SKIP %-16s        needs --star-exe (a binary built with '
                      '-D PROBLEM=star_vet)' % n)
                sel = [t for t in sel if t[0] != n]
    for n in ('mpi_ranks', 'hst_ranks', 'dt_retry_rst', 'restart_packed', 'star_cs_ring',
              'star_layer_cs', 'layer_limits', 'geo_ranks_cart', 'geo_ranks_sp', 'geo_ranks_spf',
              'geo_ranks_cs', 'cross_stall_sp', 'cross_stall_cs', 'lc_store'):
        if any(t[0] == n for t in sel) and not has_mpi(a):
            print('SKIP %-16s        needs an MPI build and an MPI launcher '
                  '(--mpirun)' % n)
            sel = [t for t in sel if t[0] != n]
    a.ray_float = built_with(a, r'Rays of rad_vet stored as:\s*float')
    print('clean VET test suite: %d tests, %s, %s x %d threads, binary %s' % (
        len(sel), 'quick' if a.quick else 'full', 'pool ' + a.pool if a.pool else
        '%d at a time' % a.jobs, a.threads, a.exe))
    t0, rows = time.time(), []
    n = dict(known=0, part=0)

    def tell(row):
        name, res, bad, wall = row
        rows.append((name, res, bad, wall))
        known = [] if bad else known_limit(res, REF.get(name, {}))
        part = not bad and any(is_skipped(v) for v in res.values())
        n['known'] += bool(known) and not part
        n['part'] += part
        left = not_judged(res, REF.get(name, {}))
        print('%-4s %-16s %6.0f s  %s%s%s' % (
            'FAIL' if bad else 'PART' if part else 'KNOWN' if known else 'PASS', name, wall,
            ' '.join('%s %s' % (k, fmt(v)) for k, v in res.items()),
            '  SKIPPED limits: ' + ' '.join(left) if left else '',
            ('  <- ' + '; '.join(bad or known)) if bad or known else ''), flush=True)
        for o in still_open(res, REF.get(name, {})):
            print('OPEN %-16s %s' % (name, o), flush=True)

    fns = {n: f for n, f, _ in sel}
    if a.pool:
        run_pool(a, fns, tell)
    else:
        with cf.ThreadPoolExecutor(a.jobs) as ex:
            for f in cf.as_completed([ex.submit(one, a, n, f) for n, f in fns.items()]):
                tell(f.result())
    nf = sum(1 for r in rows if r[2])
    print('%d passed, %d at a known limit, %d checked in part, %d failed, %.0f s' % (
        len(rows) - nf - sum(n.values()), n['known'], n['part'], nf, time.time() - t0))
    if a.record:
        json.dump({r[0]: dict(r[1], wall=r[3])
                  for r in rows}, open(a.record, 'w'), indent=1)
    sys.exit(1 if nf else 0)


if __name__ == '__main__':
    main()
