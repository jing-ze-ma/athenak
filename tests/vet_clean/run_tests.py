#!/usr/bin/env python3
"""run_tests.py: the clean VET radiation test suite (CPU; Python standard library + numpy).

usage: run_tests.py --exe PATH [--quick] [--jobs N] [--threads T] [--only NAME,...]
                    [--workdir DIR] [--mpirun CMD] [--keep] [--record FILE]
                    [--keys 'block/key=value ...']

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
import vett  # noqa: E402

DECKS = os.path.join(HERE, 'decks')
REF = json.load(open(os.path.join(HERE, 'ref', 'references.json')))


class Ctx:
    """What every test needs: the binary, its work directory and the run options."""

    def __init__(self, a, name):
        self.exe = [os.path.abspath(a.exe)]
        self.star = [os.path.abspath(a.star_exe)] if a.star_exe else None
        self.dir = os.path.join(os.path.abspath(a.workdir), name)
        self.threads = a.threads
        self.quick = a.quick
        self.mpirun = a.mpirun
        # (a value NONE removes the deck's key: e.g. a ray scheme that forbids it)
        self.keys = {k: (None if v == 'NONE' else v)
                     for k, v in (kv.split('=', 1) for kv in a.keys.split())}
        self.walls = {}   # run directory -> its wall seconds (dt_ladder's timeouts)
        self.ref = REF.get(name, {})
        shutil.rmtree(self.dir, ignore_errors=True)
        os.makedirs(self.dir)

    def run(self, deck, sub, over=None, args=(), restart=None, ranks=1, timeout=3600,
            env_add=None):
        """Run deck (a file in decks/) with block/key overrides in DIR/sub; returns the
        run directory.  restart = a restart file to continue from instead.  The --keys
        overrides go into every fresh run (the test's own overrides win); a restart takes
        only the test's own overrides, so the --keys never override what the restart file
        stored from the run it continues; a --keys key of a block the run has not is left
        out (a radiation key on a hydro / MHD deck)."""
        own = dict(over or {})
        blk = {k.split('/')[0] for k in own} | (set() if restart else set(re.findall(
            r'^\s*<(\w+)>', open(os.path.join(DECKS, deck)).read(), re.M)))
        over = dict({k: v for k, v in self.keys.items() if k.split('/')[0] in blk}, **own)
        d = os.path.join(self.dir, sub)
        os.makedirs(d, exist_ok=True)
        if restart:
            argv = ['-r', restart] + ['%s=%s' % kv for kv in own.items()]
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
            vett.make_deck(os.path.join(DECKS, deck),
                           os.path.join(d, 'in.athinput'), over)
            argv = ['-i', 'in.athinput']
        rc, wall, log = vett.run(self.exe, d, argv + list(args), ranks=ranks,
                                 threads=self.threads, mpirun=self.mpirun,
                                 timeout=timeout, env_add=env_add)
        self.walls[d] = wall
        if rc != 0:
            raise RuntimeError('%s: return code %s (see %s/run.log)' % (sub, rc, d))
        # a read outside a shell's slab of the ragged rays returns a stand-in slot: any is
        # a bug (the slab is each array's declared valid range), in every test
        m = re.findall(r'out-of-slab accesses (\S+)', log)
        if m and float(m[-1]) != 0.0:
            raise RuntimeError('%s: %s out-of-slab ray accesses (see %s/run.log)'
                               % (sub, m[-1], d))
        return d

    def runs(self, specs, at_once=6):
        """run the independent specs [(deck, sub, over, kw)] concurrently (each in its own
        directory, as run() one after the other), at most at_once at a time; returns their
        run directories in order"""
        with cf.ThreadPoolExecutor(min(len(specs), at_once)) as ex:
            fs = [ex.submit(self.run, dk, sub, ov, **kw) for dk, sub, ov, kw in specs]
            return [f.result() for f in fs]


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
    return sum(vett.warnings(open(os.path.join(d, 'run.log')).read()) for d in dirs)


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


def t_conservation_sp(c):
    n = 16 if c.quick else 40
    d = c.run('shell_sp.athinput', 'run', {'time/nlim': n})
    return am_budget(d, 'sp')


def t_conservation_cs(c):
    d = c.run('shell_cs.athinput', 'run', {'time/nlim': 12})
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
        a = am_budget(c.run('shell_%s.athinput' % g, n, o), g, True)
        out.update({n + '_' + k: a[k] for k in ('dE', 'dLz_gr', 'dLz_gr1')})
    return out


C6 = {}   # (the C6 recipe = the code defaults)


def t_layer_sc6(c):
    """the overlap SC foot and C6 (the code defaults) on layered meshes and several
    MeshBlocks along x1: the closed rotating
    shells of layer_lz, 8 cycles, verbose 2.  Per case dE, dM, dLz_gr (gas + radiation,
    no ledger): sp_lat 2:1 lateral layers, sp_iso with layer_f1 2:1 too, sp_x1b two
    MeshBlocks along x1, cs_x1b the same on the cubed sphere, cs_lay 2:1 layers on the
    cubed sphere, sp_pol 2:1 layers with the poles (overlap foot), sp_mix / cs_mix a layer
    coarser laterally and finer in x1 than its neighbour (layer_f 2:1, layer_f1 1:2).
    light, cover: CLEAN FOOT's worst light per (shell, direction) and the donors not read
    in full; ranks: sp_lat, cs_x1b, cs_lay, sp_pol 1 | 4 ranks bitwise; restart: the same
    8 against 4 + 4."""
    v = dict(C6, **{'rad_vet/verbose': 2, 'time/nlim': 8})
    ov = dict(v, **{'rad_vet/vet_gd_rotate_dt': 0})
    lat = {'mesh/nx2': 16, 'mesh/nx3': 16, 'mesh/layer_f': '2:1', 'mesh/layer_x1': 3.0,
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
                       'mesh/x3max': 2.0*np.pi, 'mesh/nx2': 16,
                       'mesh/nx3': 32, 'meshblock/nx2': 8, 'meshblock/nx3': 8})
    mix = {'mesh/layer_f1': '1:2', 'meshblock/nx1': 8, 'mesh/layout_tile_x1': 8}
    cases = (('sp', 'sp_lat', dict(ov, **lat)), ('sp', 'sp_iso', dict(ov, **iso)),
             ('sp', 'sp_mix', dict(dict(ov, **lat), **mix)),
             ('cs', 'cs_mix', dict(dict(ov, **clay), **mix, **{'mesh/nx1': 32})),
             ('sp', 'sp_x1b', dict(ov, **x1b)), ('cs', 'cs_x1b', dict(ov, **cx1b)),
             ('cs', 'cs_lay', dict(ov, **clay)), ('sp', 'sp_pol', dict(ov, **pol)))
    out, logs = {}, []
    for g, n, o in cases:
        d = c.run('shell_%s.athinput' % g, n, o)
        out.update({n + '_' + k: a for k, a in am_budget(
            d, g, True).items() if k != 'dLz'})
        logs.append(open(os.path.join(d, 'run.log')).read())
    lt = ''.join(logs)
    x = re.findall(
        r'CLEAN FOOT light per \(shell, direction\) in \| out ([-+.0-9eE]+) \| '
        r'([-+.0-9eE]+)', lt)
    out['light'] = max(float(a) for q in x for a in q) if x else 1.0
    out['cover'] = len(re.findall(r'not in full [1-9]', lt)) + (len(x) == 0)
    rk = []
    for g, n, o in cases[0], cases[2], cases[3], cases[5], cases[6], cases[7]:
        a = os.path.join(c.dir, n)
        rk.append(vett.compare_dirs(a, c.run('shell_%s.athinput' % g, n + '_np4', o,
                                             ranks=4))[1])
        b = c.run('shell_%s.athinput' % g, n + '_r', dict(o, **{
            'time/nlim': 4, 'output9/file_type': 'rst', 'output9/dcycle': 4}))
        rst = sorted(vett.glob_rst(b))[-1]
        for f in vett.bins(b) + vett.hsts(b):
            os.remove(f)
        c.run('shell_%s.athinput' % g, n + '_r', {'time/nlim': 8},
              restart=os.path.relpath(rst, b))
        out[n + '_restart'] = vett.compare_dirs(a, b, last_only=True)[1]
    out['ranks'] = max(rk)
    out['warnings'] = sum(vett.warnings(q) for q in logs)
    return out


def t_rot_bath_rst(c):
    """the rotating set (EMA ring) with an x1 Marshak end (RingHb's bath sums live: on
    reflect ends they are off, and a restart check there passes vacuously): sp, cs,
    the overlap foot, 4 ranks, 8 cycles straight against 4 + 4 through a restart: the
    largest difference of the last dumps, 0 = bitwise."""
    o = {'rad_vet/vet_gd_rotate_dt': 0.5, 'rad_vet/implicit_bc_x1max': 'marshak',
         'time/nlim': 8}
    g4 = {'sp': {'meshblock/nx1': 16, 'meshblock/nx3': 4, 'mesh/layout_tile': 4,
                 'mesh/layout_tile_x1': 16},
          'cs': {'meshblock/nx1': 8, 'mesh/layout_tile': None, 'mesh/layout_tile_x1': 8}}
    out = {}
    for g in ('sp', 'cs'):
        n, q = g + '_overlap', dict(o, **g4[g])
        a = c.run('shell_%s.athinput' % g, n, q, ranks=4)
        b = c.run('shell_%s.athinput' % g, n + '_r', dict(q, **{
            'time/nlim': 4, 'output9/file_type': 'rst', 'output9/dcycle': 4}), ranks=4)
        rst = sorted(vett.glob_rst(b))[-1]
        for x in vett.bins(b) + vett.hsts(b):
            os.remove(x)
        c.run('shell_%s.athinput' % g, n + '_r', {'time/nlim': 8},
              restart=os.path.relpath(rst, b), ranks=4)
        out[n] = vett.compare_dirs(a, b, last_only=True)[1]
    return out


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
            c.run('shell_sp.athinput', 'rst_' + t, o)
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
    layout (2:1:2, layer_rows 1:2:1, column order); ranks: bsg 1 | 4 ranks bitwise."""
    o = dict(C6, **{'rad_vet/vet_gd_rotate_dt': 0,
                    'rad_vet/implicit_ebath_x1max': 1e-3,
                    'mesh/use_polar_boundary': 'false',
                    'mesh/x1min': 1.0, 'mesh/x1max': 4.0, 'mesh/nx1': 48,
                    'mesh/x2min': 0.5*np.pi - 0.4, 'mesh/x2max': 0.5*np.pi + 0.4,
                    'mesh/ix2_bc': 'periodic', 'mesh/ox2_bc': 'periodic', 'mesh/nx2': 32,
                    'mesh/nx3': 32, 'mesh/x3max': np.pi/3.0, 'meshblock/nx1': 16,
                    'meshblock/nx2': 8, 'meshblock/nx3': 8, 'mesh/layout_tile_x1': 16,
                    'mesh/layout_invariant_mode': 'tile', 'mesh/layout_tile': 8,
                    'rad_vet/vet_gd_gl_nmu': 7, 'rad_vet/vet_gd_gl_nphi': 18,
                    'rad_vet/vet_gd_gl_stagger': 'true', 'mesh/layer_f': '2:1:2',
                    'mesh/layer_x1': '2.0:3.0', 'time/nlim': 2})
    bsg = dict(o, **{'mesh/x1max': 5.0, 'mesh/nx1': 64, 'mesh/layer_rows': '1:2:1',
                     'mesh/layer_x1': '2.3:3.9', 'mesh/layer_order': 'column'})
    out, ds = {}, []
    for n, q in (('212', o), ('bsg', bsg)):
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
    That case also on 4 MeshBlocks on 1 and 4 ranks, a restart (8 + 8) and a forced dt_retry
    with factor 1: bitwise."""
    o = {'mesh/nx1': 12, 'mesh/x1min': 1000, 'mesh/x1max': 1001, 'mesh/nx2': 16,
         'mesh/nx3': 16, 'meshblock/nx1': 12, 'meshblock/nx2': 16, 'meshblock/nx3': 16,
         'mesh/use_polar_boundary': 'false', 'mesh/ix2_bc': 'periodic',
         'mesh/ox2_bc': 'periodic', 'mesh/x2min': 0.5*np.pi - 0.8,
         'mesh/x2max': 0.5*np.pi + 0.8, 'mesh/x3max': 2.0,
         'mesh/layout_invariant_mode': 'tile', 'mesh/layout_tile': 8,
         'mesh/use_grid_stretch_r': 'true', 'mesh/f_stretch_r': -0.0009995003330834,
         'rad_vet/vet_gd_rotate_dt': 0, 'rad_vet/kappa_s': 1.2e-12,
         'rad_vet/implicit_cfl': 1e4, 'time/nlim': 120, 'problem/gas_rho': 1e12,
         'problem/gas_teq': 'false', 'problem/gas_temp': 1e-14}
    top = dict(o, **{'rad_vet/implicit_bc_x1min': 'flux',
                     'rad_vet/implicit_flux_x1min': 1e-3})
    low = dict(o, **{'rad_vet/implicit_ebath_x1max': 0.0})
    out, ds = {}, []
    for n, q in (('', top), ('low_', low)):
        d = c.run('bath_uniform.athinput', n + 'run', q)
        e = np.array([vett.read_bin(f)['vet_e'][:, :, -1].mean()
                      for f in vett.bins(d, 'vet')[-22:]])
        if not n:
            out['e_off'] = abs(e - 1.0).max()
        out[n + 'swing'] = abs(np.diff(np.log(np.maximum(e, 1e-300)), 2)).max()
        ds.append(d)
    ab = dict(top, **{'rad_vet/kappa_s': 0.0, 'rad_vet/kappa_p': 1.2e-12, 'rad_vet/arad': 1e32,
                      'problem/gas_teq': 'true', 'problem/gas_vr': 1e-4,
                      'rad_vet/gas_feedback': 'true', 'rad_vet/implicit_cfl': 100.0,
                      'time/dt_retry': 'true', 'time/nlim': 16})
    mb = dict(ab, **{'meshblock/nx2': 8, 'meshblock/nx3': 8})
    a = c.run('bath_uniform.athinput', 'abs', ab)
    b = c.run('bath_uniform.athinput', 'abs_mb', mb)
    out['abs_blocks'] = vett.compare_dirs(a, b)[1]
    out['abs_ranks'] = vett.compare_dirs(b, c.run('bath_uniform.athinput', 'abs_np4', mb,
                                                  ranks=4))[1]
    r = c.run('bath_uniform.athinput', 'abs_retry', dict(
        ab, **{'time/dt_retry_force_cycle': 4, 'time/dt_retry_force_fac': 1.0}))
    out['abs_retry'] = vett.compare_dirs(a, r)[1]
    out['abs_restart'] = restart_pair(c, 'bath_uniform.athinput', 16, 8, ab,
                                      sub='rst_')['maxdiff']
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
    out = {'warnings': 0, 'files': 0}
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
        b = c.run(deck, tag + '2', o, ranks=2, timeout=600)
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
                    'meshblock/nx2': 16, 'meshblock/nx3': 16,
                    'rad_vet/vet_gd_theta_wall': 'mirror'})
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


def restart_pair(c, deck, n, nr, over=None, ranks=1, sub=''):
    """n cycles straight vs nr cycles + restart to n: largest difference of the dumps
    (sub: a prefix of the two run directories, for a second pair in one test)."""
    o = dict(over or {}, **{'time/nlim': n})
    a = c.run(deck, sub + 'straight', o, ranks=ranks)
    o.update({'time/nlim': nr, 'output9/file_type': 'rst', 'output9/dcycle': nr})
    b = c.run(deck, sub + 'restarted', o, ranks=ranks)
    rst = sorted(vett.glob_rst(b))[-1]
    for f in vett.bins(b) + vett.hsts(b):
        os.remove(f)
    c.run(deck, sub + 'restarted', {'time/nlim': n}, restart=os.path.relpath(rst, b),
          ranks=ranks)
    for f in vett.glob_rst(b):
        os.remove(f)
    nf, mx, _ = vett.compare_dirs(a, b, last_only=True)
    return dict(files=nf, maxdiff=mx)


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


def t_trk_merge_star(c):
    """static tracks merged on their way out on layer_spin's star (three layers, the star
    history's luminosity sums on), the first rung named far out (ray_trk_rung_now), so that
    it comes in: more lines, for which the shared scratch is made anew in the middle of a
    step (grows: how often), under the arrays that lie in it.  8 cycles on 1 rank against 4
    with dbg_poison = nan (ranks; the merged lines' light too), and against 4 + 4 with a
    restart (rst): dumps and histories bitwise."""
    o = {'hydro/merge_lat_rc': None, 'hydro/merge_lat_f': None,
         'hydro/merge_lat_diag': None, 'hydro/merge_lat_one': None,
         'problem/star_ic_profile_seed_group': 'false',
         'mesh/layer_f': '2:1:2', 'mesh/layer_rows': '1:2:1',
         'mesh/layer_x1': '2.43495e12:4.52205e12', 'meshblock/nx1': 64,
         'meshblock/nx2': 4, 'meshblock/nx3': 4, 'mesh/layout_tile': 4,
         'mesh/layout_tile_x1': 64, 'output2/dcycle': 4, 'output3/dcycle': 4,
         'rad_vet/verbose': 1, 'time/nlim': 8, 'rad_vet/ray_trk': 'true',
         'rad_vet/ray_trk_old': 0, 'rad_vet/ray_trk_ang': 0.3, 'rad_vet/ray_trk_leaves': 4,
         'rad_vet/ray_trk_merge': 'true', 'rad_vet/ray_trk_rung_now': 250}
    a, b = star_run(c, 'np1', o), star_run(c, 'np4', dict(o, **{
        'rad_vet/dbg_poison': 'nan'}), ranks=4)
    h = star_run(c, 'half', dict(o, **{'time/nlim': 4, 'output9/file_type': 'rst',
                                       'output9/dcycle': 4}))
    r = star_run(c, 'rst', {'time/nlim': 8, 'output9/dcycle': 1000},
                 restart=os.path.abspath(sorted(vett.glob_rst(h))[-1]))
    log = open(os.path.join(a, 'run.log')).read()
    return dict(moves=log.count('CLEAN ray merge cycle'),
                grows=log.count('solver and hydro scratch over the intensities') - 1,
                finite=bool(np.all(np.isfinite(vett.last_bin(a, 'vet')['vet_e']))),
                ranks=vett.compare_dirs(a, b)[1],
                rst=vett.compare_dirs(a, r, last_only=True)[1])


def t_ray_start(c):
    """tracks that start a step without a stored light: it must be the steady light of the
    present state.  Every run with dbg_poison = nan, which fills an old light no build has
    made; star_small on layer_spin's layers, 3 cycles + a restart to 6.  From a restart
    written by today's rays (walk_*): poisoned against not (diff_poison), 1 rank against 4
    (diff_ranks), a forced retry of the first step against none (diff_retry).  From one
    written by the tracks: continued with the same lines (diff_same, no note, as the fresh
    start, diff_fresh; another ray_cut_pad keeps the file's lines, diff_pad), and with
    another angle; from today's with another ray cut (finite: all runs).
    notes: the runs whose number of notes is not what it should be.  dE_start: E after the
    step that starts without light, today's restart, against the tracks' own run, relative
    to the row's largest, for information."""
    o = {'hydro/merge_lat_rc': None, 'hydro/merge_lat_f': None,
         'hydro/merge_lat_diag': None, 'hydro/merge_lat_one': None,
         'problem/star_ic_profile_seed_group': 'false',
         'mesh/layer_f': '2:1:2', 'mesh/layer_rows': '1:2:1',
         'mesh/layer_x1': '2.43495e12:4.52205e12', 'meshblock/nx1': 64,
         'meshblock/nx2': 4, 'meshblock/nx3': 4, 'mesh/layout_tile': 4,
         'mesh/layout_tile_x1': 64, 'output2/dcycle': 1, 'output3/dcycle': 1,
         'rad_vet/verbose': 1, 'time/nlim': 6}
    trk, nan = {'rad_vet/ray_trk': 'true'}, {'rad_vet/dbg_poison': 'nan'}
    wr = {'output9/file_type': 'rst', 'output9/dcycle': 3, 'time/nlim': 3}
    w = star_run(c, 'walk', dict(o, **wr, **{'rad_vet/ray_trk': 'false'}), ranks=4)
    t = star_run(c, 'trk', dict(o, **wr, **trk), ranks=4)
    s0 = star_run(c, 'straight0', dict(o, **trk), ranks=4)
    s = star_run(c, 'straight', dict(o, **trk, **nan), ranks=4)
    bad, notes = 0, {s0: 0, s: 0}

    def go(sub, src, over, note, ranks=4):
        nonlocal bad
        d = os.path.join(c.dir, sub)
        os.makedirs(d, exist_ok=True)
        f = sorted(vett.glob_rst(src))[-1]
        try:
            star_run(c, sub, dict({'time/nlim': 6, 'output9/dt': 1.0e30,
                                   'output9/dcycle': 0}, **trk, **over),
                     ranks=ranks, restart=os.path.relpath(f, d))
        except RuntimeError:   # (a run stopped by the poison)
            bad += 1
        notes[d] = note
        return d

    a0 = go('walk_plain', w, {}, 1)
    a = go('walk_nan', w, nan, 1)
    a1 = go('walk_np1', w, nan, 1, ranks=1)
    rt = {'time/dt_retry': 'true'}
    r0 = go('walk_dtr', w, dict(nan, **rt), 1)
    r1 = go('walk_retry', w, dict(nan, **rt, **{'time/dt_retry_force_cycle': 3,
                                               'time/dt_retry_force_fac': 1.0}), None)
    b = go('same', t, nan, 0)
    p = go('pad', t, dict(nan, **{'rad_vet/ray_cut_pad': 4}), 0)
    e = [p, go('angle', t, dict(nan, **{'rad_vet/ray_trk_ang': 0.2}), 1),
         go('cut', w, dict(nan, **{'rad_vet/ray_cut_thick': 30.0}), 1)]
    n = 0
    for d, k in notes.items():
        log = open(os.path.join(d, 'run.log')).read()
        m = log.count("no stored light at this step's start")
        n += (m != k) if k is not None else (m < 1)
    for d in [a0, a, a1, r0, r1, b, s] + e:
        try:
            bad += not all(np.isfinite(vett.read_hst(h)[1]).all() for h in vett.hsts(d))
            bad += not (np.isfinite(vett.last_bin(d, 'vet')['vet_e']).all())
        except (OSError, ValueError, IndexError, RuntimeError):
            bad += 1
    df = lambda x, y, q=True: vett.compare_dirs(x, y, last_only=q)[1]  # noqa: E731
    out = dict(finite=int(bad == 0), nbad=bad, notes=n, diff_poison=df(a0, a),
               diff_ranks=df(a, a1), diff_retry=df(r0, r1), diff_same=df(s, b),
               diff_fresh=df(s0, s, False), diff_pad=df(s, p))
    try:
        x, y = [vett.bins(d, 'vet') for d in (a, s)]
        x, y = [vett.read_bin(q)['vet_e'] for q in (x[0], y[4])]   # (cycle 4)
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
    out = t_layer_spin(c, key)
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
    d = c.runs([(bx, 'box', key, {}), (bx, 'box_x3', dict(x3, **t5), {}),
                (bx, 'straight0', dict(sh, **key), {}),
                (bx, 'poison', dict(sh, **dict(po, **key)), {}),
                (sp, 'fofc1', dict(fo, **key), {}),
                (sp, 'fofc2', dict(fo, **dict(key, **{'meshblock/nx3': 8})), {}),
                (bx, 'box_x2', t5, {}),
                (sp, 'fofc_mean', dict(fo, **{'rad_vet/advect_face': 'mean'}), {})])
    out.update(box_wave(d[0], 'hydro_w'))
    v2, v3 = [vett.last_bin(d[i], 'hydro_w')['velx'] for i in (6, 1)]
    vh, vm = [vett.last_bin(d[i], 'vet')['vet_f1'] for i in (4, 7)]
    out['x3'] = float(np.abs(v3[:, 0] - v2[0]).max()/np.abs(v2).max())
    out['key_fofc'] = float(np.abs(vh - vm).max()/np.abs(vm).max())
    o = t_order_stiff(c, key)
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
    d = c.run(deck, tag, dict({
        'mesh/nx1': 32, 'mesh/nx2': 16, 'mesh/nx3': 16, 'meshblock/nx1': 32,
        'meshblock/nx2': 16, 'meshblock/nx3': 16, 'time/nlim': 1,
        'rad_vet/kappa_p': 1000.0,
        b + '/gamma': 4.0/3.0, 'problem/gas_teq': 'true', 'problem/e_amp': 0.0,
        'problem/lat_amp': 0.0, 'problem/rho_lat_amp': 0.0, 'problem/gas_vr': 0.0,
        'problem/gas_rot': 1e-3, 'problem/gas_rot_axis': '1,2,3'}, **over))
    s = [np.stack([np.log(v[1]['vet_e']) - 4.0/3.0*np.log(h[1]['dens']) for h, v in
                   zip(*[vett.read_blocks(vett.bins(d, q)[i]) for q in
                         (w, 'vet')])])[..., 8:24] for i in (0, -1)]
    s = (s[1] - s[0])/(1e-3*vett.last_bin(d, 'vet')['time'])
    s = np.abs(s - s.mean((0, 1, 2)))
    i = s[:, 1:-1, 1:-1].max()
    s[:, 1:-1, 1:-1] = 0.0
    return d, float(s.max()), float(i)


CS_SYM = {'time/nlim': 1, 'problem/gas_rot_axis': '1,1,0', 'problem/lat_axis': 'edge'}


def half_turn(d):
    """CS_SYM: the largest difference of E (16^2 cells per panel, 1 MeshBlock each) from
    itself after half a turn about (1, 1, 0), which swaps panels"""
    y, x = np.meshgrid(*[np.tan(np.pi/4.0*((np.arange(16) + 0.5)/8.0 - 1.0))]*2,
                       indexing='ij')
    n = np.stack([np.tensordot((x, y, np.ones_like(x)), np.array(CS_FRAME[p], float),
                               (0, 0)) for p in range(6)])
    n = (n/np.sqrt((n**2).sum(-1, keepdims=True))).reshape(-1, 3)
    i = (n @ (n[:, [1, 0, 2]]*[1, 1, -1]).T).argmax(0)
    e = np.stack([b[1]['vet_e'] for b in vett.read_blocks(vett.bins(d, 'vet')[-1])])
    e = e.reshape(len(n), -1)
    return float(np.abs(e/e[i] - 1.0).max())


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
    t, seam, inside = cs_turn(c, cs, 'turn', key)
    d = c.runs([(cs, 'fofc1', dict(fo, **dict(key, **m, **mb)), {}),
                (cs, 'fofc4', dict(fo, **dict(key, **m)), {}),
                (cs, 'sym', dict(fo, **dict(key, **m, **mb, **CS_SYM)), {}),
                (cs, 'scal', dict(fo, **dict(key, **m, **mb, **{'hydro/nscalars': 10})),
                 {})])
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
         'mesh/ix1_bc': 'outflow', 'mesh/ox1_bc': 'outflow', 'rad_vet/vet_x1_npass': None,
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


def box_wave(d, w):
    """rh_thick: rms of the wave's v1 over the cells 20 .. 79 of 96, and that of the 10
    wall cells over it"""
    v = vett.last_bin(d, w)['velx'][0]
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
    b = dict(key, **{'mhd/rsolver': 'hlld'})
    d, seam, inside = cs_turn(c, cs, 'turn', b, 'mhd', 'mhd_u_bcc')
    y = c.run(cs, 'sym', dict(b, **dict(CS_SYM, **{
        'problem/b_azi': 0.03, 'problem/b_azi_axis': '1,1,0',
        'mhd/fofc': 'true', 'mhd/dfloor': 0.9, 'mhd/dfloor_flux_limit': 'true',
        'mesh/nx2': 16, 'mesh/nx3': 16, 'meshblock/nx2': 16, 'meshblock/nx3': 16})))
    out = dict(box_wave(c.run(deck, 'box', key), 'mhd_w_bcc'), seam=seam, inside=inside,
               sym=half_turn(y))
    out.update(mhd_budgets(c, 'mhd_shell_cs.athinput', 'cs', key))
    w = out['warnings'] + warn(d) + warn(y)
    out.update(mhd_budgets(
        c, 'mhd_shell_sp.athinput', 'sp', dict(key, **{
            'mhd/rsolver': 'hlle', 'mesh/layer_f': '2:1:2', 'mesh/layer_x1': '2.0:4.0',
            'mesh/ix2_bc': 'periodic', 'mesh/ox2_bc': 'periodic', 'mesh/layout_tile': 4,
            'mesh/layout_tile_x1': 8, 'meshblock/nx1': 8, 'meshblock/nx2': 4,
            'meshblock/nx3': 4, 'problem/gas_rot': 0.02, 'problem/gas_vth': 0.02})))
    out['warnings'] += w
    return out


HYD_RS = ('llf', 'hlle', 'hllc', 'lhllc', 'roe', 'ausmpup')


def t_advect_face_all(c):
    """advect_face = hydro on every setup (Claude Opus 5.5 for Jing-Ze Ma).
    rs: advect_face's unstable box with each non-relativistic hydro Riemann solver, the
    key against mean: v_in_<rs> (linear theory 1.29e3 cm/s; HLLC 1.29e3, mean 0.96e3).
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
    order: advect_pulse's moving pulse against the one at rest (L1) at 128, 256 and 512
    cells, hllc and hlle: its order.
    cs: advect_face_cs's turning gas without the shared seam flux (reconstruct ppm4: the
    seam flux is the panels' mean) and with HLLE: seam, inside.
    pol: the full spherical-polar shell (poles) with HLLE: energy, mass and L_z drifts; 4
    ranks and restart (4 + 4) bitwise to 1 rank; no CLEAN WARNING.
    nogas: rad_vet without <hydro> or <mhd> (rad_nogas): the default runs, as mean
    (maxdiff_nogas), and only a named hydro stops (nogas_fatal 1)."""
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
    # (llf, hlle damp the wave: what is left needs solves far below it)
    sp = [(bx, 'box_' + r, dict(key, **{'hydro/rsolver': r}, **(
        TIGHT if r in ('llf', 'hlle') else {})), {}) for r in HYD_RS]
    sp += [(bx, 'box_mean_' + r, dict(mean, **{'hydro/rsolver': r}), {}) for r in HYD_RS]
    sp += [('rad_diffusion.athinput', 'ct%s_%s' % (t, r), dict(ct, **{
        'hydro/rsolver': r, 'problem/gas_vx': v}), {}) for r in HYD_RS
        for t, v in (('', 0.0), ('_shear', 1e-4))]
    sp += [(bx, 'int_' + i, dict(key, **{'time/integrator': i}), {}) for i in integ]
    sp += [(bx, 'int_mean_rk3', dict(mean, **{'time/integrator': 'rk3'}), {})]
    d = dict(zip([q[1] for q in sp], c.runs(sp)))
    out = {}
    for r in HYD_RS:
        vm = box_wave(d['box_mean_' + r], 'hydro_w')['v_in']
        out['v_in_' + r] = box_wave(d['box_' + r], 'hydro_w')['v_in']
        out['v_ratio_' + r] = out['v_in_' + r]/vm
        for t in ('', '_shear'):
            e = [vett.read_blocks(q) for q in vett.bins(d['ct%s_%s' % (t, r)], 'vet')]
            out['dE%s_%s' % (t, r)] = max(float(np.abs(b[1]['vet_e']/a[1]['vet_e'] -
                                                       1.0).max()) for a, b in
                                          zip(e[0], e[-1]))
    v3 = box_wave(d['int_rk3'], 'hydro_w')['v_in']
    for i in integ:
        out['dv_' + i] = abs(box_wave(d['int_' + i], 'hydro_w')['v_in']/v3 - 1.0)
    out['dv_mean'] = abs(box_wave(d['int_mean_rk3'], 'hydro_w')['v_in']/v3 - 1.0)
    for r in ('hllc', 'hlle'):
        L = []
        for n in (128, 256, 512):
            sub = copy.copy(c)
            sub.dir = os.path.join(c.dir, 'pulse_%s_%d' % (r, n))
            os.makedirs(sub.dir, exist_ok=True)
            sub.keys = dict(c.keys, **key, **{'hydro/rsolver': r, 'mesh/nx1': n,
                                              'meshblock/nx1': n})
            L.append(t_advect_pulse(sub)['L1'][-1])
        out['L1_' + r] = L
        out['order_' + r] = float(np.log2(L[-2]/L[-1]))
    cs = 'shell_cs.athinput'
    _, out['seam_ppm'], out['inside_ppm'] = cs_turn(c, cs, 'turn_ppm', dict(key, **{
        'hydro/reconstruct': 'ppm4', 'mesh/nghost': 4}))
    _, out['seam_hlle'], out['inside_hlle'] = cs_turn(c, cs, 'turn_hlle', dict(key, **{
        'hydro/rsolver': 'hlle'}))
    pol = {'mesh/x2min': 0.0, 'mesh/x2max': np.pi, 'mesh/ix2_bc': 'polar',
           'mesh/ox2_bc': 'polar', 'mesh/use_polar_boundary': 'true',
           'mesh/x3max': 2.0*np.pi, 'mesh/nx2': 16, 'mesh/nx3': 32, 'meshblock/nx2': 8,
           'meshblock/nx3': 8, 'time/nlim': 8, 'hydro/rsolver': 'hlle', **key}
    p = c.runs([('shell_sp.athinput', 'pol', pol, {}),
                ('shell_sp.athinput', 'pol4', pol, {'ranks': 4})])
    out.update({k + '_pol': v for k, v in am_budget(p[0], 'sp').items() if k != 'dLz_gr'})
    out['maxdiff_ranks'] = vett.compare_dirs(p[0], p[1])[1]
    sub = copy.copy(c)
    sub.dir = os.path.join(c.dir, 'pol_rst')
    os.makedirs(sub.dir, exist_ok=True)
    out['maxdiff_restart'] = restart_pair(sub, 'shell_sp.athinput', 8, 4, pol)['maxdiff']
    g = c.runs([('rad_nogas.athinput', 'nogas', {}, {}),
                ('rad_nogas.athinput', 'nogas_mean', mean, {})])
    out['maxdiff_nogas'] = vett.compare_dirs(*g)[1]
    out['nogas_fatal'] = 0
    try:
        c.run('rad_nogas.athinput', 'nogas_hydro', key)
    except RuntimeError:
        lg = open(os.path.join(c.dir, 'nogas_hydro', 'run.log')).read()
        out['nogas_fatal'] = int('FATAL' in lg and 'needs <hydro> or <mhd>' in lg)
    out['warnings'] = warn(*d.values(), *p, *g)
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
    for R in (30, 100, 300, 2000):
        err = 0.0
        for n in (2, 3):
            nx = {2: 8, 3: 8, n: 32}
            d = c.run('shell_sp.athinput', 'x%d_%d' % (n, R), {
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
                'rad_vet/implicit_ebath_x1max': 1e-12})
            f = np.moveaxis(vett.last_bin(d, 'vet')['vet_phi%d' % n], 3 - n, 0)
            out['warnings'] += warn(d)
            F = f[16].sum() - f[14].sum()
            err = max(err, abs(float(F/ref['%d_%d' % (R, n)]) - 1.0))
        out['err_%d' % R] = err
    return out


def t_face_surface(c):
    """face_surface with face_donor_both: the closed rotating shell, every 4th theta ring
    100 times as dense, thin share lowered as in layer_lz, without and with 2:1 layers, 12
    cycles: the drifts of energy, mass, the L_z with its ledger (dLz) and the L_z of gas +
    radiation alone (dLz_gr: what the thin share takes off); acts: the largest
    relative change of a dump by the two keys; maxdiff: 4 ranks, and a restart on 4 ranks
    from cycle 6, against 1 rank."""
    o = {'mesh/nx2': 16, 'mesh/nx3': 16, 'mesh/ix2_bc': 'periodic',
         'mesh/ox2_bc': 'periodic', 'mesh/layout_tile_x1': 16, 'meshblock/nx1': 16,
         'meshblock/nx2': 8, 'meshblock/nx3': 8, 'time/nlim': 12,
         'problem/rho_step_lat': 100, 'problem/rho_step_dir': 2, 'problem/rho_step_n': 4,
         'rad_vet/closure_w_c0': 1e-3,
         'rad_vet/closure_w_c1': 0.02}
    keys = {'rad_vet/face_surface': 'true', 'rad_vet/face_donor_both': 'true'}
    out = dict(warnings=0)
    for n, lay in (('sp', {}), ('lay', {'mesh/layer_f': '2:1', 'mesh/layer_x1': 3.0})):
        p = dict(o, **dict(lay, **keys))
        off, one, four, leg = c.runs([
            ('shell_sp.athinput', n + '_off', dict(o, **lay), {}),
            ('shell_sp.athinput', n, p, {}),
            ('shell_sp.athinput', n + '_r4', p, {'ranks': 4}),
            ('shell_sp.athinput', n + '_leg', dict(p, **{
                'time/nlim': 6, 'output9/file_type': 'rst', 'output9/dcycle': 6}), {})])
        go = c.run('shell_sp.athinput', n + '_rst', {
            'time/nlim': 12, 'output9/dcycle': 1000}, restart=vett.glob_rst(leg)[-1],
            ranks=4)
        a = am_budget(one, 'sp')
        out.update({n + '_' + k: a[k] for k in ('dE', 'dM', 'dLz', 'dLz_gr')})
        out[n + '_acts'] = vett.compare_dirs(off, one)[2]
        out[n + '_maxdiff'] = max(vett.compare_dirs(one, four)[1],
                                  vett.compare_dirs(one, go, last_only=True)[1])
        out['warnings'] += warn(one, four, go)
    return out


# the cubed-sphere panels' axes (cubed_sphere::PanelFrame): a, b, n
CS_PANELS = np.array([[[0, 1, 0], [0, 0, 1], [1, 0, 0]], [[-1, 0, 0], [0, 0, 1], [0, 1,
                                                                                  0]],
                      [[0, -1, 0], [0, 0, 1], [-1, 0, 0]], [[0, 1, 0], [-1, 0, 0], [0, 0,
                                                                                    1]],
                      [[1, 0, 0], [0, 0, 1], [0, -1, 0]], [[0, 1, 0], [1, 0, 0], [0, 0,
                                                                                  -1]]],
                     float)


def t_lat_force_cs(c):
    """lat_force on the cubed sphere, 16 x 16 cells a panel, E ~ 1 + 0.3 mu about a
    vertex, every other cell along xi or eta of each panel 1, 3 or 10 times as dense, the
    lateral pressure by depth: max |n.F/n.Phi - 1| of the cell's flux F (force) against
    its mean energy flux Phi, n the stepped faces' normal, where n.Phi > 0.3 of its max.
    in: the dense cells inside the panels, seam: those at a panel's edge and corners."""
    n, out, w = 16, {}, 0
    x = 0.25*np.pi*(2.0*(np.arange(n) + 0.5)/n - 1.0)
    et, xi = np.meshgrid(x, x, indexing='ij')
    k, j = np.meshgrid(range(n), range(n), indexing='ij')
    sm = ((k % (n - 1) == 0) | (j % (n - 1) == 0))[None, :, :, None]
    a, b, m = [CS_PANELS[:, q, :, None, None]
               for q in range(3)]   # (panel, component, k, j)
    r = a*np.tan(xi) + b*np.tan(et) + m
    r = r/np.sqrt((r*r).sum(1, keepdims=True))
    ph = np.stack([-r[:, 1], r[:, 0], 0*r[:, 0]], 1)/np.hypot(r[:, 0], r[:, 1])[:, None]
    fr = (r, np.cross(ph, r, axis=1), ph)   # the dumps' frame: r, theta, phi
    for R, q in ((1, 2), (3, 2), (3, 3), (10, 2), (10, 3)):
        nf = (a*np.cos(xi) - m*np.sin(xi)) if q == 2 else (b*np.cos(et) - m*np.sin(et))
        d = c.run('shell_cs.athinput', 'x%d_%d' % (q, R), {
            'mesh/nx1': 8, 'meshblock/nx1': 8, 'mesh/nx2': n, 'mesh/nx3': n,
            'meshblock/nx2': n, 'meshblock/nx3': n, 'time/nlim': 1,
            'time/evolution': 'kinematic', 'hydro/rsolver': 'advect',
            'problem/gas_rot': 0, 'problem/gas_vr': 0, 'problem/rho_lat_amp': 0,
            'problem/gas_rho': 1e4,
            'problem/gas_temp': 1e-12, 'problem/e_amp': 0, 'problem/e_out': 1e-8,
            'problem/lat_amp': 0.3, 'problem/rho_step_lat': R,
            'problem/rho_step_dir': q if R != 1 else None,   # (read only with a step)
            'problem/user_hist': 'false', 'problem/am_hist': 'false',
            'rad_vet/kappa_s': 1, 'rad_vet/kappa_p': 0})
        bl = [[y for _, y in vett.read_blocks(vett.bins(d, v)[-1])] for v in
              ('vet', 'hydro_u')]
        f, g = [sum(np.array([y[v + str(i + 1)] for y in bl[0]])*(e*nf).sum(1)[..., None]
                    for i, e in enumerate(fr)) for v in ('vet_f', 'vet_phi')]
        rho = np.array([y['dens'] for y in bl[1]])
        s = (np.abs(g) > 0.3*np.abs(g).max()) & (rho > 0.5*rho.max())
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
    return restart_pair(c, 'shell_sp.athinput', 16, 8)


def t_restart_cs(c):
    return restart_pair(c, 'shell_cs.athinput', 8, 4)


def trk_redo(c, o, fr):
    """dt_retry, tracks: cycle 4 fails at its end and is redone at the same dt, by the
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
    cut_*: in the first step, which is redone (ClosureRedo), the ray cut falls from shell
    24 to 0 and the stored rays are re-made below their base (pad 16): as with every shell
    stored from the start (pad 32), and after a restart.  (The redo put I^0 back without
    its layout: every old ray was read shells off, the top ones past the array's end.)
    ray_trk with a stored light: a step that fails after its build has written over the
    light of two steps before, so its redo takes the other second-order formula.  There
    maxdiff and redo_maxdiff take a failure of stage 1, before the build (bits again), and
    TrkRedo adds the failure at the step's end."""
    o = {'time/nlim': 16, 'time/dt_retry': 'true'}
    trk = (str(c.keys.get('rad_vet/ray_trk', 'false')).lower() == 'true' and
           str(c.keys.get('rad_vet/ray_trk_old', '3')) != '0')
    st1 = {'time/dt_retry_force_stage': 1} if trk else {}
    a = c.run('shell_sp.athinput', 'straight', o)
    b = c.run('shell_sp.athinput', 'retry1', dict(o, **st1, **{
        'time/dt_retry_force_cycle': 4, 'time/dt_retry_force_fac': 1.0}))
    g = c.run('shell_sp.athinput', 'retry05', dict(o, **{'time/dt_retry_force_cycle': 4,
                                                         'time/dt_retry_force_fac': 0.5}))
    nf, mx, _ = vett.compare_dirs(a, b)
    nret = [open(os.path.join(x, 'run.log')).read().count('DT_RETRY cycle=')
            for x in (b, g)]
    out = dict(files=nf, maxdiff=mx, retries_fac1=nret[0], retries_fac05=nret[1])
    fr = {'time/dt_retry_force_cycle': 4, 'time/dt_retry_force_redo': 'true'}
    r = c.run('shell_sp.athinput', 'redo1',
              dict(o, **dict(fr, **st1, **{'time/dt_retry_force_fac': 1.0})))
    out['redo_maxdiff'] = vett.compare_dirs(a, r)[1]
    out.update(trk_redo(c, o, fr) if trk else
               dict(redo_restored=0, redo_twin=0.0, redo_dt_err=0.0))
    fr['time/dt_retry_force_fac'] = 0.5
    lo = dict(o, **dict(fr, **{'time/nlim': 8, 'mesh/nghost': 3, 'mesh/nx2': 16,
                               'mesh/nx3': 16, 'meshblock/nx2': 16, 'meshblock/nx3': 16,
                               'rad_vet/vet_gd_theta_wall': 'mirror'}))
    r = c.run('shell_sp.athinput', 'redo05', lo)
    t = open(os.path.join(r, 'run.log')).read()
    out.update(redo05_retry_lines=t.count('CLEAN RETRY'),
               redo05_warnings=vett.warnings(t))
    b = c.run('shell_sp.athinput', 'redo05_mb1x2', dict(lo, **{'meshblock/nx3': 8}))
    out['redo05_layout_maxdiff'] = vett.compare_dirs(r, b)[1]
    c.dir = os.path.join(c.dir, 'redo_rst')
    out['redo05_restart_maxdiff'] = restart_pair(c, 'shell_sp.athinput', 16, 5,
                                                 dict(o, **fr))['maxdiff']
    cut = dict(FOOT, **{'mesh/use_polar_boundary': 'false', 'mesh/nx1': 32,
                        'mesh/f_stretch_r': -np.log(5/3), 'meshblock/nx1': 32,
                        'rad_vet/kappa_s': 0.3, 'rad_vet/ray_cut_r': 0.003,
                        'rad_vet/implicit_ebath_x1max': 1.0, 'rad_vet/implicit_cfl': 30,
                        'problem/e_out': 3.0, 'rad_vet/verbose': 1, 'time/nlim': 4})
    d = c.dir
    c.dir = os.path.join(d, 'cut')
    out['cut_restart_maxdiff'] = restart_pair(c, 'bath_uniform.athinput', 4, 2,
                                              cut)['maxdiff']
    a = os.path.join(c.dir, 'straight')
    t = open(os.path.join(a, 'run.log')).read()
    out['cut_remakes'] = t.count('CLEAN ray TD re-make cycle 0 ')
    b = c.run('bath_uniform.athinput', 'pad32', dict(cut, **{'rad_vet/ray_cut_pad': 32}))
    out['cut_pad_maxdiff'] = vett.compare_dirs(a, b)[1]
    c.dir = d
    return out


# ---------------------------------------------------------------------------------------
# layout invariance (tile mode): 1 MeshBlock vs 2 x 2 MeshBlocks, bitwise

TIGHT = geotests.TIGHT

# star settings the layout test cannot take: the 2 x 2 difference (bound 1e-8) is 7e-8 on
# the 60 deg wedge with GL 7 x 18 and 8e-8 with the budget norms; dfloor_keep_velocity
# creates energy where the density floor acts (no floor_pay with this ideal gas)
LAYOUT_OFF = {'mesh/x3max': 1.5707963267948966,
              'rad_vet/vet_gd_gl_nmu': 16, 'rad_vet/vet_gd_gl_nphi': 32,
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
    # (GL 8 x 16, 128 directions, not LAYOUT_OFF's 16 x 32: the mirror walls' tables
    # (vet_gd_wall_flux) cost ~n^2 per wall point, 239 of a run's 320 s at 512 (hangA);
    # the same paths: tile mode, mirror and vacuum theta walls, a band of 27 cells over
    # 16 theta rows, as hst_ranks 4746d9c25)
    o.update({'rad_vet/vet_gd_gl_nmu': 8, 'rad_vet/vet_gd_gl_nphi': 16})
    out = {}
    for tag, wall, mb2 in (('1x2', 'mirror', 16), ('2x2', 'vacuum', 8)):
        o['rad_vet/vet_gd_theta_wall'] = wall
        a = c.run('shell_sp.athinput', 'mb1_' + wall, dict(o))
        b = c.run('shell_sp.athinput', 'mb' + tag, dict(o, **{'meshblock/nx2': mb2,
                                                              'meshblock/nx3': 8}))
        nf, mx, mr = vett.compare_dirs(a, b)
        out['maxdiff_' + tag], out['maxrel_' + tag] = mx, mr
    o.update({'rad_vet/vet_gd_theta_wall': 'mirror', 'hydro/dfloor_flux_limit': 'true',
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
                            'mesh/nx3': 64, 'mesh/layout_tile': 8, 'meshblock/nx2': 16,
                            'rad_vet/vet_gd_theta_wall': 'mirror',
                            'rad_vet/vet_gd_gl_nmu': 8, 'rad_vet/vet_gd_gl_nphi': 16})
    out = {'warnings': 0}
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
    """tile mode (8 x 8 tiles) on the cubed sphere, an optically thin rotating shell with
    turning rays (GL 10 x 12, rotating set): one MeshBlock per panel vs 2 x 2, 8 cycles:
    identical; dark: the same with closure_ray_min = 1 (most cells hold no rays).  The
    rays' flux through a lateral MeshBlock face is one value, the upper cell's.  dE, dLz
    of the 2 x 2 run."""
    o = {'time/nlim': 8, 'mesh/nghost': 3, 'mesh/nx2': 16, 'mesh/nx3': 16,
         'meshblock/nx2': 16, 'meshblock/nx3': 16, 'rad_vet/kappa_p': 0.1,
         'rad_vet/kappa_e': 0.1, 'rad_vet/kappa_s': 0.5, 'rad_vet/vet_gd_rotate_dt': 0.1}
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


def t_order_time(c, key=None, fine=False):
    """deck D (spherical shell, Marshak walls), dynamic gas (hllc, the production path;
    kinematic advect carries no IEN flux and no coordinate sources, an O(dt) term in T):
    time step halved 2 (quick) or 4 times at a fixed grid from deck D's dt/2 (dt itself
    is pre-asymptotic for the half-range flux's blend); successive orders of E, F_r and T
    (order2_: the pair before the last); the rungs run in parallel.  fine = True
    (order_time itself): dt 1/128 ... 1/2048 instead, also in --quick (orders
    2.00; 1.90-1.96 until deck D's rays had the moments' theta walls)."""
    if fine:
        dts = [0.0078125, 0.00390625, 0.001953125, 0.0009765625, 0.00048828125]
    else:
        dts = [0.0078125, 0.00390625, 0.001953125]
        dts = ([] if c.quick else [0.03125, 0.015625]) + dts
    S = {'E': [], 'F': [], 'T': []}
    dyn = {'time/evolution': 'dynamic', 'hydro/rsolver': 'hllc'}
    dirs = c.runs([('deckD.athinput', 'dt%g' % dt, dict(dyn, **dict(key or {}, **{
        'time/dt_fixed': dt})), {}) for dt in dts], at_once=5)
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
        out['order2_' + k] = p[-2]
    return out


def t_order_time_cells(c):
    """order_time's deck on 64 x 16 x 16 cells, where many crossings of the tracks are
    shorter than c dt, one run of dt 1/256 to t = 0.5625: E and F_r of a phi row against
    the full store of the old light (a value at every crossing, dt 1/1024; the lines'
    set 16 12).  err_: relative L1; max_E: the worst cell.  The full store's own errors
    at dt 1/256: err_E 1.51e-5, err_F 3.63e-5, max_E 7.6e-5; limits twice that.  Values
    of the lag at points with a curve between them blew up here (max_E 0.96) and passed
    order_time; without the past velocity in the lag's source max_E is 3.3e-3."""
    n = {'nx1': 64, 'nx2': 16, 'nx3': 16}
    o = {'%s/%s' % (b, k): v for b in ('mesh', 'meshblock') for k, v in n.items()}
    d = c.run('deckD.athinput', 'run', dict(o, **{
        'time/evolution': 'dynamic', 'hydro/rsolver': 'hllc', 'time/dt_fixed': 0.00390625,
        'time/tlim': 0.5625, 'rad_vet/ray_trk': 'true', 'rad_vet/ray_trk_ang': 0.3}))
    m = vett.last_bin(d, 'vet')
    r = np.loadtxt(os.path.join(HERE, 'ref', 'order_time_cells.txt')).reshape(2, 8, 64)
    out = {}
    for k, x, y in (('E', m['vet_e'], r[0]), ('F', m['vet_f1'], r[1])):
        x = np.asarray(x).reshape(16, 16, 64)[0, ::2]
        out['err_' + k] = float(np.abs(x - y).sum()/np.abs(y).sum())
        if k == 'E':
            out['max_E'] = float(np.abs(x/y - 1.0).max())
    return out


def t_trk_store(c):
    """tracks with old light, merged, gas in motion: 4 ranks against 1 where a batch's
    light takes less memory than the cells on their way between the ranks (order_time's
    deck, 0.5 M cells, ray_trk_store 0.001): largest difference of E, F_r"""
    n = {'nx1': (128, 64), 'nx2': (64, 32), 'nx3': (64, 32)}
    o = {'%s/%s' % (b, k): v[i] for i, b in enumerate(('mesh', 'meshblock'))
         for k, v in n.items()}
    m = [vett.last_bin(c.run('deckD.athinput', 'r%d' % r, dict(o, **{
        'mesh/layout_tile': 32, 'mesh/layout_tile_x1': 64, 'time/evolution': 'dynamic',
        'hydro/rsolver': 'hllc', 'time/dt_fixed': 0.00390625, 'time/tlim': 0.01171875,
        'rad_vet/ray_trk': 'true', 'rad_vet/ray_trk_ang': 0.3, 'rad_vet/ray_trk_old': 3,
        'rad_vet/ray_trk_leaves': 4, 'rad_vet/ray_trk_merge': 'true',
        'rad_vet/ray_trk_store': 0.001}), ranks=r), 'vet') for r in (1, 4)]
    x = [np.array([a['vet_e'], a['vet_f1']]) for a in m]
    return {'finite': bool(np.all(np.isfinite(x))), 'ranks': float(np.abs(x[0] - x[1]).max())}


def t_trk_numbers(c):
    """the time term of the tracks' walk for light and depths of every size, 0 and numbers
    below the floats' smallest full one too: how many combinations give no number.  (m35's
    vacuum met one, a held lag of 1e-38 where no light entered: no deck of a few cells did)"""
    d = c.run('deckD.athinput', 'run', {'problem/trk_numbers': 1, 'time/nlim': 0})
    m = re.search(r'TRKNUMBERS TrkCrossTime (\d+) TrkOldMix (\d+)',
                  open(os.path.join(d, 'run.log')).read())
    return {'cross_time': int(m.group(1)), 'old_mix': int(m.group(2))}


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
            o.update({'mesh/nx2': 8, 'meshblock/nx2': 8,
                      'rad_vet/vet_gd_theta_wall': 'mirror'})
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
            o.update({'mesh/nx2': 8, 'meshblock/nx2': 8,
                      'rad_vet/vet_gd_theta_wall': 'mirror'})
        out['restart_' + g] = restart_pair(c, 'rhse_%s.athinput' % g, 6, 3, o,
                                           sub=g + '_')['maxdiff']
    return out


def t_order_steady_per(c):
    """order_steady with periodic theta walls for moments and rays, as the stars have
    them (lat_l2 = 2, a whole wave over the wedge: deck D's half wave jumps there)."""
    return t_order_steady(c, {
        'mesh/ix2_bc': 'periodic', 'mesh/ox2_bc': 'periodic', 'problem/lat_l2': 2.0,
        'rad_vet/vet_gd_gl_nmu': 3})



# ray_local's own 126 directions on periodic theta walls (ray_local, ray_book_local: no
# vet_gd_gl_nmu / nphi, no theta mirrors), lat_l2 2 as order_steady_per
ORDER_LOC = {'mesh/ix2_bc': 'periodic', 'mesh/ox2_bc': 'periodic', 'problem/lat_l2': 2.0,
             'rad_vet/vet_gd_gl_nmu': None, 'rad_vet/vet_gd_gl_nphi': None}


def t_order_time_loc(c):
    """order_time (the fine ladder) on ORDER_LOC's deck D: for ray_local's own set"""
    return t_order_time(c, ORDER_LOC, fine=True)


def t_order_steady_loc(c):
    """order_steady on ORDER_LOC's deck D: for ray_local's own set"""
    return t_order_steady(c, ORDER_LOC)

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
    o = dict(TIGHT, **{'mesh/ix2_bc': 'periodic', 'mesh/ox2_bc': 'periodic',
                       'rad_vet/vet_gd_gl_nmu': 3})
    for tag, rho, kap, t0, t1 in (('', 1.0e5, 2.0e-6, 32, 64),
                                  ('_flux', 1.0e11, 2.0e-12, 64, 192)):
        s0 = c.run('deckD.athinput', 'start' + tag, dict(o, **{
            'mesh/nx1': 64, 'meshblock/nx1': 64, 'problem/gas_teq': 'true',
            'problem/gas_temp': 1.0e-6, 'problem/gas_rho': rho, 'rad_vet/kappa_p': kap,
            'rad_vet/kappa_s': kap, 'rad_vet/arad': 1.0e23, 'rad_vet/implicit_cfl': 1.0e6,
            'rad_vet/rays_td_init': 'static', 'rad_vet/steady_init': 'given',
            'time/evolution': 'dynamic', 'hydro/rsolver': 'hllc', 'time/tlim': t0,
            'time/dt_fixed': 0.25, 'output9/file_type': 'rst', 'output9/dt': 1.0e30}))
        rst = os.path.abspath(vett.glob_rst(s0)[-1])
        S = {'E': [], 'F': []}
        for d in c.runs([('', 'cfl%d%s' % (16*dt, tag), {
                'time/dt_fixed': dt, 'time/tlim': t1}, {'restart': rst})
                for dt in (4.0, 2.0, 1.0, 0.5)], at_once=4):
            m = vett.last_bin(d, 'vet')
            S['E'].append(m['vet_e'][..., 4:60])
            S['F'].append(m['vet_f1'][..., 4:60])
        for k, v in S.items():
            out['err_' + k + tag], out['order_' + k + tag] = succ_orders(v)
    return out


def t_order_time_fine(c):
    """order_time: deck D, dynamic hllc, the fine ladder dt 1/128 ... 1/2048."""
    return t_order_time(c, fine=True)


def t_order_time_mixed(c):
    """order_time with scattering mixed in (kappa_s 0.2), dynamic gas: the gas
    temperature's order with a scattering share."""
    return t_order_time(c, {'rad_vet/kappa_s': 0.2})


def t_order_fref(c):
    """order in time of the reference force (force_reference = wb_level) on the three
    grids: the radiative envelope of wb_sp / wb_cs (and its Cartesian twin, 10 optical
    depths, scattering only), moved by the radial velocity rh_v1 sin^3.  Each rung starts
    from one restart file, 16 steps of dt 0.004 past t = 0 (the first step of a start at
    rest has an error of its own), and runs to 0.128 with dt 0.004, 0.002, 0.001;
    successive differences.  Without exchange the reference's work is all that E takes
    from the moving gas.  The file's reference is for dt 0.004: the finer rungs must make
    their own."""
    o = dict(WB_LVL, **dict(TIGHT, **{
        'mesh/layout_tile_x1': None, 'meshblock/nx1': 48, 'rad_vet/kappa_s': 10.0,
        'problem/rh_v1': 0.02, 'time/tlim': 1e30, 'output3/file_type': 'bin',
        'output3/bin_double': 'true', 'output3/dt': 1e30, 'output3/variable': 'vet',
        'output9/file_type': 'rst', 'output9/dcycle': 16, 'time/dt_fixed': 0.004,
        'time/nlim': 16}))
    sp = {'mesh/nx2': 8, 'meshblock/nx2': 8, 'rad_vet/vet_gd_theta_wall': 'mirror'}
    sets = [(g, '') for g in ('cart', 'sp', 'cs')]
    first = c.runs([('rhse_%s.athinput' % g, '%s%s_start' % (g, a), dict(
        o, **(sp if g == 'sp' else {})), {}) for g, a in sets], at_once=6)
    rst = [os.path.abspath(vett.glob_rst(d)[-1]) for d in first]
    jobs = [(n, q) for q in range(len(sets)) for n in range(3)]
    dirs = c.runs([('rhse_%s.athinput' % sets[q][0], '%s%s_%d' % (*sets[q], n), {
        'time/dt_fixed': 0.004/2**n, 'time/nlim': 16 + 16*2**n,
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
    ... 1: thresholds far outside hold it.  dt 1/128 ... 1/2048 as order_time; cycles:
    the rungs whose cycle count is not 1/dt (an extra rounding step spoils the last
    orders)."""
    d0, out = c.dir, {'cycles': 0}
    for tag, (c0, c1) in geotests.HOLD.items():
        c.dir = os.path.join(d0, tag)
        r = t_order_time(c, {'rad_vet/kappa_s': 0.8,
                             'rad_vet/closure_w_c0': c0,
                             'rad_vet/closure_w_c1': c1}, fine=True)
        out.update({'%s_%s' % (k, tag): v for k, v in r.items()
                    if not k.startswith('order2')})
        for d in glob.glob(os.path.join(c.dir, 'dt*')):
            n = vett.last_bin(d, 'vet')['cycle']
            out['cycles'] += int(n != round(1.0/float(os.path.basename(d)[2:])))
    c.dir = d0
    return out


def t_order_space_d(c, ks):
    """SPACE ladder on deck D (sp shell, Marshak walls, 3-D): nx1 32, 64, 128 with nx2 =
    nx3 = nx1/4 (one MeshBlock), periodic theta, lat_amp 0, dynamic gas (hllc), dt fixed
    1/128 on every level (its time error cancels in the differences), kappa_s = ks; each
    level against the next finer one restricted 2:1 in r, theta and phi (SPACEORD so.py);
    successive orders of E, F_r, T, and F_theta (reported only: its exact value is 0
    here, so it is noise around zero)."""
    o = {'mesh/ix2_bc': 'periodic', 'mesh/ox2_bc': 'periodic',
         'rad_vet/vet_gd_theta_wall': 'periodic', 'rad_vet/vet_gd_gl_nmu': 3,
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
    for m in (64, 128, 256, 512):
        d = c.run('wave_cart.athinput', 'T%d' % m, dict(o, **{'time/dt_fixed': tl/m}))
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


# ---------------------------------------------------------------------------------------
# literature tests with reference solutions

def t_nlte(c, eps_tag, deck):
    """two-level-atom NLTE atmosphere (e.g. Jiang 2021 sec. 4.5): J against the exact
    transport solution of the same atmosphere, L1 over 1e-3 < tau < 1e5."""
    d = c.run(deck, 'run')
    m = vett.last_bin(d, 'vet')
    x1 = vett.cell_centres(d)[0]
    E = m['vet_e'].mean(axis=(0, 1))
    tau = 1.0e-3*(np.exp(10.0 - x1) - 1.0)
    t, J = np.loadtxt(os.path.join(HERE, 'ref', 'nlte_exact_eps%s.txt' % eps_tag)).T
    s = (tau > 1e-3) & (tau < 1e5)
    ex = np.interp(np.log(tau[s]), np.log(t), J)
    return dict(L1=float(np.abs(E[s] - ex).sum()/ex.sum()))


def t_nlte_eps1e_1(c):
    return t_nlte(c, '1e-1', 'nlte_eps1e-1.athinput')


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
        c.run('mhd_equil.athinput', 'merge_lat_rc', {'mhd/merge_lat_rc': '0.5'})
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


def mhd_budgets(c, deck, g, over, nb3=8):
    """the closed <mhd> + <rad_vet> problems of mhd_vet / mhd_geneos, 8 cycles: a second
    MeshBlock layout, 2 MPI ranks, restart (4 + 4 cycles), a forced dt_retry with factor 1
    and div B; mass, energy (gas + magnetic + radiation) and L_z drifts"""
    def diff(x, y):
        return max(vett._bin_diff(p, q)[0]
                   for p, q in vett.pairs(vett.bins(x), vett.bins(y)))
    mb = dict(over, **{'meshblock/nx3': nb3})
    if g == 'cs':
        mb['meshblock/nx2'] = 8
    a = c.run(deck, g, over)
    b = c.run(deck, g + '_mb', mb)
    r = c.run(deck, g + '_mpi', mb, ranks=2)
    t = c.run(deck, g + '_retry', dict(over, **{'time/dt_retry_force_cycle': 4,
                                                'time/dt_retry_force_fac': 1.0}))
    out = {g + '_layout': diff(a, b), g + '_ranks': diff(b, r), g + '_retry': diff(a, t),
           g + '_divb': divb_max(a)}
    sub = copy.copy(c)
    sub.dir = os.path.join(c.dir, g + '_rst')
    os.makedirs(sub.dir, exist_ok=True)
    out[g + '_restart'] = restart_pair(sub, deck, 8, 4, over)['maxdiff']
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
        out[g + '_dLz'] = float(np.abs(lz - lz[0]).max()/np.abs(hst_col(u, 'Lgz')).max())
    out[g + '_dE'], out[g + '_moved'] = rel_drift(e), rel_drift(er)
    out['warnings'] = warn(a, b, r, t)
    return out


MHD_CASES = (('cs', 'mhd_shell_cs.athinput'), ('sp', 'mhd_shell_sp.athinput'),
             ('ct', 'mhd_box.athinput'))


def mhd_cases(c, over):
    out = {'warnings': 0}
    for g, deck in MHD_CASES:
        r = mhd_budgets(c, deck, g, over.get(g, {}))
        out['warnings'] += r.pop('warnings')
        out.update(r)
    return out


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
    return mhd_cases(c, {g: k for g, _ in MHD_CASES})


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


def mhd_wave(c, tag, mode, prat, x, di, n, eta=0.0, ead=0.0, over=None):
    """one radiation-MHD wave, one period: (d c_ph/c_ph, d damping / omega, exact damping
    per radian, warnings); the mode's amplitude = the left eigenvector . the k Fourier
    amplitudes of the dumps."""
    amp = 1.0e-3
    o, w, left, kv, t, s = mhd_wave_keys(mode, prat, x, di, n, eta, ead)
    d = c.run('mhd_wave.athinput', tag, dict(o, **(over or {})))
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
    """the fast magnetosonic wave of mhd_radwave (P_rad/P_gas 1, along x1, 32 cells, one
    period), time step T/64 ... T/512: x = 1e-6 (exchange stiffness z = dt
    (c kappa + 4 c kappa a T^3/(rho c_v)) 2.9 ... 0.36), x = 100 (stiff, z ~ 1e8) and x =
    1 (z ~ 1e6) with Ohmic and ambipolar diffusion (explicit in the stages; _rkg: by the
    Strang RKG super-steps around the step); successive
    orders of E, v_x and the transverse field (the budget's default tolerances: the thin
    wave's E error is at the solve tolerance, reported)."""
    out = {}
    for tag, x, eta, ead in (('', 1.0e-6, 0.0, 0.0), ('_stiff', 100.0, 0.0, 0.0),
                             ('_ni', 1.0, 0.02, 0.005), ('_rkg', 1.0, 0.02, 0.005)):
        o = mhd_wave_keys('fast', 1.0, x, 'x1', 32, eta, ead)[0]
        tl = o['time/tlim']
        o.update({'time/cfl_number': 10.0, 'output1/dt': tl, 'output2/dt': tl})
        if tag == '_rkg':   # (the Strang RKG super-steps wrap the step)
            o.update({'mhd/use_rkg_sts': 'true', 'mhd/rkg_strang': 'true'})
        S = {'E': [], 'v': [], 'B': []}
        for m in (64, 128, 256, 512):
            d = c.run('mhd_wave.athinput', 'T%d%s' % (m, tag),
                      dict(o, **{'time/dt_fixed': tl/m}))
            u = vett.last_bin(d, 'mhd_w_bcc')
            S['E'].append(vett.last_bin(d, 'vet')['vet_e'])
            S['v'].append(u['velx'])
            S['B'].append(u['bcc2'])
        for k, v in S.items():
            out['err_' + k + tag], out['order_' + k + tag] = succ_orders(v)
    return out


MHDWAVE_SC = (('fast', 1.0, 100.0), ('alfven', 1.0, 1.0), ('fast', 10.0, 0.01),
              ('slow', 10.0, 0.01))


def t_mhd_radwave_sc(c):
    """mhd_radwave's waves along x1 with the RAY closure (closure_form = extrap1, the
    short-characteristics Eddington tensor) in place of D = I/3: a trapped fast wave
    (P_rad/P_gas 1, x = 100), an Alfven wave (x = 1) and fast and slow waves in thin-ish
    gas (P_rad/P_gas 10, x = 0.01), 32 and 64 cells, against the eigenmode of the
    Eddington moment system (vett.radmhd_root): phase speed and damping errors."""
    out = {'err_cph': [], 'err_damp': [], 'warnings': 0}
    for i, (mode, p, x) in enumerate(MHDWAVE_SC):
        r = [mhd_wave(c, 'sc%d_%s_%d' % (i, mode, n), mode, p, x, 'x1', n)
             for n in (32, 64)]
        out['err_cph'].append(abs(r[1][0]))
        out['err_damp'].append(abs(r[1][1]))
        out['warnings'] += r[0][3] + r[1][3]
    return out


def t_rot_restart(c):
    """the rotating set across its switches (ROTFIX2): the cubed-sphere shell of layout_cs
    (GL 10 x 12, 3-D turns: the general remap of I^n) with a new set every step
    (vet_gd_rotate_dt = dt_fixed), 1 rank: 8 cycles straight vs 4 + a restart to 8
    (maxdiff_restart: I^n and its set carried by the file) and a forced dt_retry of cycle
    4 with factor 1 (maxdiff_retry: the retried switch remaps the same I^n), bitwise."""
    o = {'time/nlim': 8, 'mesh/nghost': 3, 'mesh/nx2': 16, 'mesh/nx3': 16,
         'meshblock/nx2': 16, 'meshblock/nx3': 16, 'rad_vet/kappa_p': 0.1,
         'rad_vet/kappa_e': 0.1, 'rad_vet/kappa_s': 0.5, 'time/dt_fixed': 0.01,
         'rad_vet/vet_gd_rotate_dt': 0.01}
    out = {'maxdiff_restart': restart_pair(c, 'shell_cs.athinput', 8, 4, o)['maxdiff']}
    # a new set every 3 steps: the one build (closure_one = late) of the
    # steps whose I^n, I^{n-1} share the set; the restart at 4 lands on the step after a
    # switch, so cycle 5's one build takes the set of I^{n-1} from the file
    out['maxdiff_restart_slow'] = restart_pair(
        c, 'shell_cs.athinput', 8, 4, dict(o, **{'rad_vet/vet_gd_rotate_dt': 0.03}),
        sub='slow_')['maxdiff']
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

# the rotating-set arm: the set turns every dt_rot (sp: R136's GL 11 x 12 about z; cs:
# RSG's GL 10 x 12 about a 3-D axis), switched abruptly at step-aligned block boundaries
# with I^n remapped (ROTFIX2: no closure average over sets)
WB_ROT = {'rad_vet/vet_gd_gl_nphi': 12, 'rad_vet/vet_gd_gl_stagger': 'true'}
WB_ROT_SP = dict(WB_ROT, **{'rad_vet/vet_gd_rotate_dt': 2.0, 'rad_vet/vet_gd_gl_nmu': 11})
WB_ROT_CS = dict(WB_ROT, **{'rad_vet/vet_gd_rotate_dt': 0.5, 'rad_vet/vet_gd_gl_nmu': 10})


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


def t_wb(c, deck, rot, lvl, tlim, top=None):
    """max v / c_s of the envelope with the fixed set and with the rotating one; lvl:
    wb_level's envelope (WB_LVL) to tlim on 4 ranks (top: that run's own keys), and 20
    cycles: 1 vs 4 ranks, 10 + a restart and a forced dt_retry at cycle 4 against straight
    (maxdiff, bitwise)"""
    out = {}
    for tag, o in (('', None), ('_rot', rot)):
        d = c.run(deck, 'run' + tag, o)
        v = hst_col(os.path.join(d, 'rh.user.hst'), 'vcs_max')
        out['vmax_over_cs' + tag] = float(v.max())
    o = dict(WB_LVL, **lvl)
    d = c.run(deck, 'lvl', dict(o, **dict(top or {}, **{'time/tlim': tlim})), ranks=4)
    out['lvl_vmax_over_cs'] = float(hst_col(os.path.join(d, 'rh.user.hst'),
                                            'vcs_max').max())
    o.update({'time/nlim': 20, 'time/dt_retry': 'true'})
    a = c.run(deck, 'lvl_r4', o, ranks=4)
    out['lvl_ranks_maxdiff'] = vett.compare_dirs(c.run(deck, 'lvl_r1', o), a)[1]
    out['lvl_retry_maxdiff'] = vett.compare_dirs(a, c.run(deck, 'lvl_retry', dict(o, **{
        'time/dt_retry_force_cycle': 4, 'time/dt_retry_force_fac': 1.0}), ranks=4))[1]
    out['lvl_restart_maxdiff'] = restart_pair(c, deck, 20, 10, o, ranks=4)['maxdiff']
    out['warnings'] = warn(*[os.path.join(c.dir, t) for t in
                             ('lvl', 'lvl_r1', 'lvl_r4', 'lvl_retry', 'restarted')])
    return out


def t_wb_sp(c):
    return t_wb(c, 'rhse_sp.athinput', WB_ROT_SP, {
        'mesh/nx2': 8, 'meshblock/nx2': 8, 'rad_vet/vet_gd_theta_wall': 'mirror'}, 1.0)


def t_wb_ext(c):
    """gas at rest over a potential with a bottom and a top, where p has extrema: max
    v/c_s at 96 (and 192) cells.  iso: T constant, the background is exact (closed walls;
    dE: the relative drift of the total energy).  poly: a T gradient, exact ghosts (a
    closed wall has its own first-order error), second order.  lin: T goes on changing
    where the potential turns, both turns on a cell face, so a half cell there spans
    almost no potential (a star whose light force crosses gravity): second order too; a
    walk whose density runs off there moves the gas at 0.2 c_s.  off: wb_ext_ref = false,
    whose faces drop the background at the extrema, must move; keep: wb_ext_keep = true
    in its place, at rest.  sense: a bump of the gas,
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
    off = {'hydro/wb_ext_ref': 'false', 'hydro/wb_ext_keep': 'false'}
    keep = {'hydro/wb_ext_ref': 'false', 'hydro/wb_ext_keep': 'true'}
    fine = {'mesh/nx1': 192, 'meshblock/nx1': 96}
    bump = {'mesh/x1min': 1.6, 'mesh/f_stretch_r': -np.log(1.25), 'mesh/ix1_bc': 'user',
            'mesh/ox1_bc': 'user', 'problem/flow': 'pulse', 'problem/bump': 0.1,
            'problem/s0': 1.755, 'problem/delta': 0.05, 'time/nlim': 4}
    d = c.runs([('wb_ripple.athinput', t, o, {}) for t, o in (
        ('iso', {}), ('off', off), ('poly', poly), ('poly2', dict(poly, **fine)),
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
    return t_wb(c, 'rhse_cs.athinput', WB_ROT_CS, {}, 0.5, n16)


def t_mhd_wb(c):
    """wb_sp / wb_cs under <mhd>: max v / c_s of the envelope at rest on sp, cs and
    Cartesian, static WB without a field, with a force-free one (field: the monopole 1e-3
    on sp and cs, an oblique uniform field on Cartesian) and with eos = general (geneos,
    not cs); restart: sp with the field, 10 + 10 cycles.  dyn: Cartesian with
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
    out = {'static': [], 'field': [], 'geneos': [], 'dyn': [], 'warnings': 0}

    def vmax(g, tag, o):
        d = c.run('mhd_rhse_%s.athinput' % g, g + tag, o)
        out['warnings'] += warn(d)
        return float(hst_col(os.path.join(d, 'rh.user.hst'), 'vcs_max').max())
    for g, fld in (('sp', mono), ('cs', mono), ('ct', unif)):
        out['static'].append(vmax(g, '', {}))
        out['field'].append(vmax(g, '_field', fld))
        if g != 'cs':
            out['geneos'].append(vmax(g, '_geneos', ge))
    for tag, o in (('_dyn', {}), ('_dyn_field', unif), ('_dyn_geneos', ge)):
        out['dyn'].append(vmax('ct', tag, dict(dyn, **o)))
    out['monopole'] = vmax('sp', '_mono', {'problem/rh_b1': 0.1})
    out['restart_maxdiff'] = restart_pair(
        c, 'mhd_rhse_sp.athinput', 20, 10, dict(mono, **{
            'output2/file_type': 'bin', 'output2/bin_double': 'true', 'output2/dt': 1e30,
            'output2/variable': 'mhd_w_bcc'}))['maxdiff']
    return out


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
    for g, o in (('sp', {'rad_vet/vet_gd_band_colat': 5}), ('cs', cs)):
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
        'mesh/use_grid_stretch_r': 'true', 'rad_vet/vet_gd_rotate_dt': 0,
        'rad_vet/verbose': 2}


def t_open_end_sp(c):
    """the light at open x1 faces in cells 1.5 to 2.4 deep: a scattering shell at E = 3 drains
    into baths E = 1 at both ends, 200 cycles.  The end cells' E and cell flux (what pushes the
    gas) against exact 1-D light (make_open_end_ref.py: 321 radii, 1500 steps, extrapolated in
    the step), relative.  Shared-track rays"""
    r = c.run('bath_uniform.athinput', 'run', dict(FOOT, **{
        'mesh/use_polar_boundary': 'false', 'mesh/nx1': 32, 'mesh/f_stretch_r': -np.log(5/3),
        'meshblock/nx1': 32, 'rad_vet/kappa_s': 0.3, 'rad_vet/ray_cut_r': 0.003,
        'rad_vet/implicit_cfl': 30, 'problem/e_out': 3.0, 'time/nlim': 200,
        'output1/dcycle': 200, 'rad_vet/ray_trk': 'true'}))
    x = vett.read_bin(vett.bins(r, 'vet')[-1])
    e, f = (x[q].mean((0, 1)) for q in ('vet_e', 'vet_f1'))
    return {'cycle': int(x['cycle']), 'time': float(x['time']),
            'dE_end': max(abs(e[0]/1.1389 - 1), abs(e[-1]/1.1257 - 1)),
            'dF_end': max(abs(f[0]/-0.3249 - 1), abs(f[-1]/0.2263 - 1))}


def t_trk_equator(c):
    """shared-track rays on a wedge whose theta limits are given to 10 digits: the face at the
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
            'time/nlim': 5, 'output1/dcycle': 5, 'rad_vet/ray_trk': 'true'}))
        x.append(vett.read_bin(vett.bins(r, 'vet')[-1]))
    a, b = x
    return {'cycle': int(b['cycle']),
            'dE': float(np.abs(b['vet_e']/a['vet_e'] - 1).max()),
            'dF': float(np.abs(b['vet_f1'] - a['vet_f1']).max()/np.abs(a['vet_f1']).max())}


def t_ray_foot(c):
    """the overlap foot on a spherical-polar wedge (periodic theta and phi, logarithmic
    shells, fixed directions, the shell_sp gas).  light: the largest error of a shell's
    light per direction (CLEAN FOOT, in | out), neg: the largest -I before the guard (0:
    none negative), over all sweeps; dE, dM, dLz of the closed shell, 8 cycles; ranks: 2 x
    2 MeshBlocks on 1 | 4 ranks; restart: 8 cycles against 4 + 4; uniform: max |E - 1|
    between two baths of E = 1; full: the donors read in full, with the readers beyond
    the walls: every cell and direction; any: radii at equal steps (a lattice of tables),
    one MeshBlock against 2 along x1 on 2 ranks; poles: the whole sphere with a lump of
    light, 32 MeshBlocks on 1 | 4 ranks (donors in other blocks of the same rank), and
    (in uniform) between the two baths; walls_mirror, _vacuum: theta walls of each
    kind, the worst light per (shell, direction); walls_dE, _dM: the mirror's books."""
    o = FOOT
    shell = dict(o, **{'mesh/x1max': 2.0, 'mesh/f_stretch_r': -np.log(2.0),
                       'problem/r0': 1.5, 'time/nlim': 8})
    four = dict(shell, **{'meshblock/nx2': 16, 'meshblock/nx3': 16})
    bath = dict(o, **{'mesh/f_stretch_r': -np.log(5.0/3.0),
                      'mesh/use_polar_boundary': 'false'})
    out = dict(restart=restart_pair(c, 'shell_sp.athinput', 8, 4, shell)['maxdiff'])
    a = os.path.join(c.dir, 'straight')
    b, q = (c.run('shell_sp.athinput', 'ranks%d' % n, four, ranks=n) for n in (1, 4))
    u = c.run('bath_uniform.athinput', 'bath', bath)
    even = dict(shell, **{'mesh/use_grid_stretch_r': 'false', 'mesh/layout_tile_x1': 16})
    e, f = (c.run('shell_sp.athinput', 'any%d' % n, dict(even, **{
        'meshblock/nx1': 32//n}), ranks=n) for n in (1, 2))
    ball = {k: o[k] for k in o if k.startswith('rad_vet/') or 'layout' in k}
    v = c.run('bath_uniform.athinput', 'ball', ball)
    lump = dict(ball, **{'problem/vet_test': 'sph_shell', 'problem/e_amp': 1.0,
                         'problem/r0': 4.0, 'problem/width': 0.3, 'problem/lat_amp': 0.5,
                         'problem/lat_l2': 3.0, 'problem/lat_l3': 5.0, 'mesh/nx2': 32,
                         'mesh/nx3': 64, 'meshblock/nx2': 8, 'meshblock/nx3': 8,
                         'time/nlim': 2})
    g, h = (c.run('bath_uniform.athinput', 'lump%d' % n, lump, ranks=n) for n in (1, 4))
    light = np.array([m for d in (a, b, q, e, f, g, h) for m in re.findall(
        r'CLEAN FOOT .*in \| out (\S+) \| (\S+) .*guard \(all sweeps\) (\S+)',
        open(os.path.join(d, 'run.log')).read())], dtype=float)
    out.update(light=light[:, :2].max(), neg=max(0.0, -light[:, 2].min()),
               ranks=vett.compare_dirs(b, q)[1], warnings=warn(a, b, q, u, v, e, f, g, h),
               any=vett.compare_dirs(e, f)[1], poles=vett.compare_dirs(g, h)[1],
               uniform=max(float(np.abs(x['vet_e'] - 1.0).max())
                           for d in (u, v) for f in vett.bins(d, 'vet')
                           for _, x in vett.read_blocks(f)))
    out['full'] = int(re.search(r'donors read in full (\d+) of',
                                open(os.path.join(a, 'run.log')).read()).group(1))
    am = am_budget(a, 'sp')
    out.update({k: am[k] for k in ('dE', 'dM', 'dLz')})
    for w in ('mirror', 'vacuum'):
        d = c.run('shell_sp.athinput', 'walls_' + w, dict(shell, **{
            'mesh/ix2_bc': 'reflect', 'mesh/ox2_bc': 'reflect',
            'rad_vet/vet_gd_theta_wall': w}))
        x = re.findall(r'CLEAN FOOT .*in \| out (\S+) \| (\S+)',
                       open(os.path.join(d, 'run.log')).read())
        out['walls_' + w] = max(float(a) for q in x for a in q) if x else 1.0
        out['warnings'] += warn(d) - (w == 'vacuum')   # (names the wall mismatch)
    am = am_budget(os.path.join(c.dir, 'walls_mirror'), 'sp')
    out.update(walls_dE=am['dE'], walls_dM=am['dM'])
    return out


def t_ray_foot_geo(c):
    """the overlap foot on the cubed sphere (closed logarithmic shell, 8 cycles: light and
    neg as in ray_foot, the books, 1 | 4 ranks, restart; 96 blocks on 1 | 2 | 5 ranks;
    uniform: max |E - 1| between two baths, density x 100 in every other cell; uniform_sp:
    the same on a spherical-polar wedge, steps along theta | phi), under <mhd>
    (the closed shells of mhd_vet on both sphere grids: mhd_budgets, light, neg) and on a
    Cartesian box with open x2 walls (radwaves of 10 % along xyz, 16^3, 8 cycles: box_E
    the HRFLUX books' energy with the outflow, box_ranks 1 | 4 ranks)."""
    o = {'mesh/use_grid_stretch_r': 'true', 'rad_vet/vet_gd_rotate_dt': 0,
         'rad_vet/verbose': 2}
    cs = dict(o, **{'mesh/f_stretch_r': -np.log(3.0)})
    four = dict(cs, **{'mesh/nx2': 16, 'mesh/nx3': 16, 'meshblock/nx2': 8,
                       'meshblock/nx3': 8, 'mesh/layout_tile': 8, 'time/nlim': 8})
    out = dict(restart=restart_pair(c, 'shell_cs.athinput', 8, 4, four)['maxdiff'])
    a = os.path.join(c.dir, 'straight')
    b = c.run('shell_cs.athinput', 'ranks4', four, ranks=4)
    # many blocks per rank, with edge-on cells whose branch the table changes
    many = dict(four, **{'mesh/nx2': 32, 'mesh/nx3': 32, 'time/nlim': 2})
    m = [c.run('shell_cs.athinput', 'many%d' % q, many, ranks=q) for q in (1, 2, 5)]
    out.update(ranks=max(vett.compare_dirs(*x)[1] for x in ((a, b), m[:2], m[::2])))
    # at this ratio of the radii some rays have no stencil cell on their branch
    q = 0.987621252863452
    edge = dict(four, **{
        'mesh/x1max': q**-16, 'mesh/f_stretch_r': 16*np.log(q), 'mesh/ix1_bc': 'outflow',
        'mesh/ox1_bc': 'outflow', 'time/nlim': 2, 'output1/dt': 0, 'output1/dcycle': 1,
        'rad_vet/kappa_p': 0.0, 'rad_vet/kappa_s': 1.0, 'rad_vet/gas_feedback': 'false',
        'rad_vet/implicit_bc_x1min': 'marshak', 'rad_vet/implicit_bc_x1max': 'marshak',
        'rad_vet/implicit_ebath_x1min': 1.0, 'rad_vet/implicit_ebath_x1max': 1.0,
        'problem/gas_temp': 1e-8, 'problem/e_amp': 0.0, 'problem/lat_amp': 0.0,
        'problem/gas_rot': 0.0, 'problem/gas_vr': 0.0, 'problem/rho_lat_amp': 0.0,
        'problem/rho_step_lat': 100.0, 'problem/rho_step_dir': 2})
    u = c.run('shell_cs.athinput', 'edge', edge)
    # the same bath on a spherical-polar wedge, density steps along theta | phi
    bath = {k: v for k, v in edge.items() if k.split('/')[0] in ('rad_vet', 'problem')
            and k != 'problem/rho_lat_amp'}   # (shell_sp does not read it)
    sb = dict(FOOT, **bath, **{'mesh/x1max': 2.0, 'mesh/f_stretch_r': -np.log(2.0),
                               'mesh/ix1_bc': 'outflow', 'mesh/ox1_bc': 'outflow',
                               'rad_vet/implicit_cfl': 4.0, 'problem/e_out': 1.0,
                               'problem/gas_rho': 1.0, 'time/nlim': 2, 'output1/dt': 0,
                               'output1/dcycle': 1})
    us = [c.run('shell_sp.athinput', 'edge_sp%d' % d, dict(sb,
                                                           **{'problem/rho_step_dir': d}))
          for d in (2, 3)]
    for tag, runs in (('uniform', [u]), ('uniform_sp', us)):
        out[tag] = max(float(np.abs(x['vet_e'] - 1.0).max()) for r in runs
                       for f in vett.bins(r, 'vet') for _, x in vett.read_blocks(f))
    am = am_budget(a, 'cs')
    out.update({k: am[k] for k in ('dE', 'dM', 'dLz')})
    sp = dict(o, **{'mesh/f_stretch_r': -np.log(2.0), 'mesh/x1max': 2.0,
                    'problem/r0': 1.5,
                    'mesh/nx2': 32, 'mesh/nx3': 32, 'meshblock/nx2': 32,
                    'meshblock/nx3': 32, 'mesh/x2min': 0.5*np.pi - 0.8,
                    'mesh/x2max': 0.5*np.pi + 0.8, 'mesh/x3max': 2.0,
                    'mesh/ix2_bc': 'periodic', 'mesh/ox2_bc': 'periodic'})
    w = 0
    for g, k, nb3 in (('cs', cs, 8), ('sp', sp, 16)):   # (sp: the halo is 12 cells)
        out.update({'mhd_' + q if not q.startswith('mhd') else q: v for q, v in
                    mhd_budgets(c, 'mhd_shell_%s.athinput' % g, g, k, nb3).items()})
        w += out.pop('mhd_warnings')
    light = np.array([m for d, _, f in os.walk(c.dir) if 'run.log' in f
                      for m in re.findall(
        r'CLEAN FOOT .*in \| out (\S+) \| ([^\s;]+).*guard \(all sweeps\) ([^\s;]+)',
        open(os.path.join(d, 'run.log')).read())], dtype=float)
    out.update(light=light[:, :2].max(), neg=max(0.0, -light[:, 2].min()))
    box = {'mesh/nghost': 3, 'mesh/nx1': 16, 'mesh/nx2': 16, 'mesh/nx3': 16,
           'mesh/x3max': 1.0, 'mesh/layout_tile': 8, 'meshblock/nx1': 16,
           'meshblock/nx2': 8, 'meshblock/nx3': 8, 'time/tlim': 1e30, 'time/nlim': 8,
           'problem/radwave_dir': 'xyz', 'problem/radwave_eig': 'false',
           'problem/radwave_amp': 0.1, 'mesh/ix2_bc': 'outflow', 'mesh/ox2_bc': 'outflow',
           'rad_vet/implicit_bc_x2min': 'marshak', 'rad_vet/implicit_bc_x2max': 'marshak',
           'rad_vet/verbose': 1}
    p, q = (c.run('wave_cart.athinput', 'box%d' % n, box, ranks=n) for n in (1, 4))
    e = re.findall(r'HRFLUX books .* res_E (\S+)',
                   open(os.path.join(p, 'run.log')).read())
    out.update(box_E=float(np.abs(np.array(e, dtype=float)).max()),
               box_ranks=vett.compare_dirs(p, q)[1],
               warnings=w + warn(a, b, u, p, q, *m, *us))
    return out


def t_ray_foot_layers(c):
    """the overlap foot on a layered wedge (layer_f 2:1:2), keys as in ray_foot.  light,
    neg: as there, every shell; itf, pairs: the light at the two 2:1 interfaces, the
    fewest (shell, direction) pairs of a sweep; full: the interfaces' donors read in full;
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
    log = ''.join(open(os.path.join(d, 'run.log')).read() for d in (a, b))
    x = np.array(re.findall(r'CLEAN FOOT .*in \| out (\S+) \| (\S+) .*interfaces (\S+) '
                            r'\((\d+) .*guard \(all sweeps\) (\S+)', log), dtype=float)
    out.update(light=x[:, :2].max(), itf=x[:, 2].max(), pairs=int(x[:, 3].min()),
               neg=max(0.0, -x[:, 4].min()), ranks=vett.compare_dirs(a, b)[1],
               warnings=warn(a, b, u), full=sum(int(m) for m in re.findall(
                   r'interface \d+: donors read in full (\d+)', log))//2,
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
    """the tracks' light at the ray cut: S - n.grad S/chi of the line's first cell, also
    where the line only clips a corner of it and S jumps to the cell before.  An opaque
    thin wedge (5 optical depths a cell), E up and down by 25 % from two cells to the next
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
        'problem/width': 1.0, 'rad_vet/kappa_s': 16.0, 'problem/lat_amp': 0.5,
        'problem/lat_l2': 8, 'problem/lat_l3': 4,
        'rad_vet/ray_trk': 'true', 'rad_vet/ray_trk_ang': 0.3})
    d = c.run('shell_sp.athinput', 'run', dict(o, **{'rad_vet/ray_cut_now': 8}))
    log = open(os.path.join(d, 'run.log')).read()
    neg = sum(int(v) for v in re.findall(r'mean light < 0: (\d+)', log) +
              re.findall(r'told J <= 0 in (\d+)', log))
    return dict(neg=neg, warnings=warn(d),
                cut='%s>%s' % re.search(r'CLEAN ray cut cycle 0 shell (\d+) -> (\d+)',
                                        log).groups())


def t_ray_cut_restart(c):
    """a ray cut that moves during the run, each with a restart across it, on an opaque
    spherical-polar wedge; largest difference of the dumps.  drop: light of 3 between
    baths of 1, so the cut falls to shell 0 in the first step, whose
    redos put the first light back into a store that was re-made below it (drops: its
    first shells before and after; a read past the store's end stopped the run); 2 + 2
    steps on 2 x 2 MeshBlocks, the restart on 2 ranks.  down: a front that drives the cut
    down shell by shell (moves: how many in steps 1 to 7) through 4 MeshBlocks along x1,
    4 + 4, the restart on 2 ranks.  rise: from down's file at step 4 with the cut
    set to shell 0, so it rises at once (rises), restarted once more 2 steps later."""
    o = dict(FOOT, **{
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

    a = pair('drop', dict(o, **{'problem/e_out': 3.0, 'rad_vet/implicit_cfl': 30}), 4, 2,
             2)
    out['drops'] = '%s>%s' % log(
        a, r'CLEAN ray TD re-make cycle 0 base (\d+) -> (\d+)')[0]
    a = pair('down', dict(o, **{'rad_vet/implicit_ebath_x1max': 3.0,
                                'rad_vet/implicit_cfl': 5}, **x1), 8, 4, 2)
    out['moves'] = len(log(a, r'CLEAN ray cut cycle [1-7] shell'))
    b = c.run(deck, 'rise', {'time/nlim': 8, 'rad_vet/ray_cut_now': 0,
                             'rad_vet/ray_td_base': 0}, restart=rst(a, 4))
    out['rises'] = '%s>%s' % log(b, r'CLEAN ray cut cycle 4 shell (\d+) -> (\d+)')[0]
    d = c.run(deck, 'rise_rst', {'time/nlim': 8, 'output9/dcycle': 1000},
              restart=rst(b, 2))
    out['rise'] = vett.compare_dirs(b, d, last_only=True)[1]
    for q in (a, b, os.path.join(c.dir, 'drop')):
        for f in vett.glob_rst(q):
            os.remove(f)
    return out


def t_ray_cut_limb(c):
    """the core's limb in the rays' mu map (ray_jiang_lean_limb, ScJlxLimbRows) only with
    no ray cut: an opaque wedge of 4 MeshBlocks along x1 between baths of 3 at E = 1, the
    cut at shell 0 from the first step until the light has settled (closes: the step's
    cut); 40 steps, restarted before that (before, on 2 ranks) and after it (after: a map
    not made anew when the cut leaves 0 differs from the restart's), largest difference
    of the last dump."""
    o = dict(FOOT, **{
        'mesh/use_polar_boundary': 'false', 'mesh/f_stretch_r': -np.log(5.0/3.0),
        'mesh/nx1': 32, 'mesh/nx2': 16, 'mesh/nx3': 16, 'meshblock/nx1': 8,
        'meshblock/nx2': 16, 'meshblock/nx3': 16, 'mesh/layout_tile_x1': 8,
        'time/nlim': 40, 'time/cfl_number': 0.9, 'rad_vet/verbose': 1,
        'rad_vet/kappa_s': 0.1, 'rad_vet/ray_cut_pad': 2, 'rad_vet/ray_cut_r': 0.1,
        'rad_vet/implicit_cfl': 30, 'rad_vet/implicit_ebath_x1min': 3.0,
        'rad_vet/implicit_ebath_x1max': 3.0, 'output9/file_type': 'rst',
        'output9/dcycle': 1})
    deck, out = 'bath_uniform.athinput', {}
    a = c.run(deck, 'straight', o)
    out['closes'] = '%s>%s' % re.findall(
        r'CLEAN ray cut cycle [1-9]\d* shell (\d+) -> (\d+)',
        open(os.path.join(a, 'run.log')).read())[0]
    for tag, m, n in (('before', 30, 2), ('after', 36, 1)):
        b = c.run(deck, tag, {'time/nlim': 40, 'output9/dcycle': 1000}, ranks=n,
                  restart=os.path.relpath(sorted(vett.glob_rst(a))[m],
                                          os.path.join(c.dir, 'x')))
        out[tag] = vett.compare_dirs(a, b, last_only=True)[1]
    for f in vett.glob_rst(a):
        os.remove(f)
    return out


def t_ray_rst_light(c):
    """a restart file whose rays' old light is of other directions than the run's
    (ray_rst_light): the open wedge on 2 x 2 MeshBlocks, 6 steps, files of step 3 with the
    global directions (ray_jiang_lean = false) and with the local ones; old: the global
    one without the header's directions tag, as older codes wrote it.  1 = stopped with the
    message: old and the tagged file read with ray_jiang_lean = true (stop_old,
    stop_global), the local file with false (stop_local).  ray_rst_light = drop: the light
    is not read (drop_note, drop_none: HrTdInit starts as from a file without any); the
    same run from the tagged file and on 4 ranks, and restarted once more with the key
    still named (drop_*).  old with false, and the local
    file with true, with and without the key, go on as the straight runs (same_*); tag_*:
    the tag of new files, 8 + 16 for local."""
    o = dict(LEAN_SHELL, **{'mesh/nx2': 16, 'mesh/nx3': 16, 'meshblock/nx2': 8,
                            'meshblock/nx3': 8, 'time/nlim': 6, 'rad_vet/verbose': 1,
                            'output9/file_type': 'rst', 'output9/dcycle': 3,
                            'output8/file_type': 'bin', 'output8/variable': 'vet_rayj',
                            'output8/bin_double': 'true', 'output8/dt': 1e30})
    lean, out, st, fl = 'rad_vet/ray_jiang_lean', {}, {}, {}
    go = {'time/nlim': 6, 'output9/dcycle': 1000}
    drop = dict(go, **{lean: 'true', 'rad_vet/ray_rst_light': 'drop'})

    def flags(b):   # (the offset of hv[2] in the slope block's header, its bits)
        i = b.index(b'M1TIME2A') + 8 + 8 + 8 + 16
        return i, int(np.frombuffer(b[i:i + 8])[0])

    def diff(a, b):
        return vett.compare_dirs(a, b, last_only=True)[1]

    def stopped(sub, rst, v):
        try:
            c.run('', sub, dict(go, **{lean: v}), restart=rst)
        except RuntimeError:
            return int('ray_rst_light = drop' in open(os.path.join(
                c.dir, sub, 'run.log')).read())
        return 0

    for t, v in (('global', 'false'), ('local', 'true')):
        st[t] = c.run('shell_sp.athinput', t, dict(o, **{lean: v}))
        fl[t] = os.path.abspath(sorted(vett.glob_rst(st[t]))[1])
        out['tag_' + t] = flags(open(fl[t], 'rb').read())[1] & 24
    b = open(fl['global'], 'rb').read()
    i, f = flags(b)
    fl['old'] = fl['global'][:-4] + '_old.rst'
    open(fl['old'], 'wb').write(b[:i] + np.float64(f & ~24).tobytes() + b[i + 8:])
    # the first step without a stored light starts from the steady light of its state:
    # steps too short for the state and the light to move (implicit_cfl 0.01), so the
    # straight run's J of step 2 is still the steady light of the start; the same step
    # from the file of step 1 without the tag, dropped (first_max, first_rms: J over the
    # straight run's less 1)
    s = c.run('shell_sp.athinput', 'still', dict(o, **{
        lean: 'true', 'time/nlim': 2, 'rad_vet/implicit_cfl': 0.01, 'output9/dcycle': 1}))
    b = open(sorted(vett.glob_rst(s))[1], 'rb').read()
    i, f = flags(b)
    fl['still'] = os.path.abspath(os.path.join(s, 'still_old.rst'))
    open(fl['still'], 'wb').write(b[:i] + np.float64(f & ~24).tobytes() + b[i + 8:])
    a = c.run('', 'first', dict(drop, **{'time/nlim': 2}), restart=fl['still'])
    e = np.concatenate([np.ravel(next(iter(p.values()))/next(iter(q.values()))) - 1.0
                        for (_, p), (_, q) in zip(*[vett.read_blocks(vett.bins(
                            d, 'vet_rayj')[-1]) for d in (a, s)])])
    out['first_max'] = float(np.max(np.abs(e)))
    out['first_rms'] = float(np.sqrt(np.mean(e*e)))
    st['still'] = s
    out['stop_old'] = stopped('s_old', fl['old'], 'true')
    out['stop_global'] = stopped('s_global', fl['global'], 'true')
    out['stop_local'] = stopped('s_local', fl['local'], 'false')
    a = c.run('', 'drop', dict(drop, **{'output9/dcycle': 1}), restart=fl['old'])
    log = open(os.path.join(a, 'run.log')).read()
    out['drop_note'] = log.count('NOTE ray_rst_light = drop')
    out['drop_none'] = log.count('the restart file has no I^n')
    out['drop_global'] = diff(a, c.run('', 'd_global', drop, restart=fl['global']))
    out['drop_ranks'] = diff(a, c.run('', 'd_ranks', drop, restart=fl['old'], ranks=4))
    again = sorted(vett.glob_rst(a))[1]   # (of step 5)
    out['drop_rst'] = diff(a, c.run('', 'd_rst', go, restart=os.path.abspath(again)))
    for t, r, k in (('old', 'old', {lean: 'false'}), ('local', 'local', {}),
                    ('local_drop', 'local', drop)):
        out['same_' + t] = diff(st['global' if r == 'old' else r],
                                c.run('', 'c_' + t, dict(go, **k), restart=fl[r]))
    # a Cartesian mesh: tag 8 + 32, + 16 with ray_jiang_lean's set; each file with its own
    # set as the straight run (same_cart), with the other stopped (stop_cart, of 2)
    oc = {'time/nlim': 4, 'time/tlim': 1e30, 'output9/file_type': 'rst',
          'output9/dcycle': 2}
    out['stop_cart'], out['same_cart'] = 0, 0.0
    for t, v, w in (('false', 'false', 'true'), ('true', 'true', 'false')):
        s = c.run('rad_shadow.athinput', 'cart_' + t, dict(oc, **{lean: v}))
        f = os.path.abspath(sorted(vett.glob_rst(s))[1])
        out['tag_cart_' + t] = flags(open(f, 'rb').read())[1] & 56
        out['same_cart'] = max(out['same_cart'], diff(s, c.run(
            '', 'cart_c_' + t, {'time/nlim': 4, 'output9/dcycle': 1000}, restart=f)))
        out['stop_cart'] += stopped('cart_s_' + t, f, w)
        st['cart_' + t] = s
    for d in list(st.values()) + [a]:
        for f in vett.glob_rst(d):
            os.remove(f)
    return out


def t_ray_retry(c):
    """tracks: a step that is tried again finds its old light whole.  ray_cut_restart's
    front, whose cut walks down shell by shell through 4 MeshBlocks along x1; the first
    two attempts of cycle 4 fail at their end, each time after the build that takes the
    light of two steps before, and dt is halved (retries).  With what a failed attempt
    leaves of the light set to NaN before the next (diff_poison), on 2 ranks (diff_ranks)
    and after a restart from the end of that step (diff_restart): bitwise.  moves: the
    cut's moves told in cycle 4, all attempts.  once: a third run whose stage 1 fails,
    before the build, tried again at the same dt: as no failure (diff_stage1)."""
    o = dict(FOOT, **{
        'mesh/use_polar_boundary': 'false', 'mesh/f_stretch_r': -np.log(5.0/3.0),
        'mesh/nx1': 32, 'meshblock/nx1': 8, 'mesh/layout_tile_x1': 8,
        'rad_vet/verbose': 1, 'rad_vet/kappa_s': 0.3, 'rad_vet/ray_cut_pad': 2,
        'rad_vet/implicit_ebath_x1max': 3.0, 'rad_vet/implicit_cfl': 5, 'time/nlim': 8,
        'time/dt_retry': 'true', 'rad_vet/ray_trk': 'true', 'rad_vet/ray_trk_ang': 0.3})
    f = {'time/dt_retry_force_cycle': 4, 'time/dt_retry_force_fac': 0.5,
         'time/dt_retry_force_n': 2}
    nan, deck = {'rad_vet/dbg_poison': 'nan'}, 'bath_uniform.athinput'
    s = c.run(deck, 'straight', o)
    g = c.run(deck, 'stage1', dict(o, **{
        'time/dt_retry_force_cycle': 4, 'time/dt_retry_force_fac': 1.0,
        'time/dt_retry_force_stage': 1}))
    a = c.run(deck, 'retry', dict(o, **f, **{'output9/file_type': 'rst',
                                            'output9/dcycle': 5}))
    b = c.run(deck, 'poison', dict(o, **f, **nan))
    p = c.run(deck, 'ranks', dict(o, **f, **nan), ranks=2)
    r = c.run(deck, 'rst', {'time/nlim': 8, 'output9/dcycle': 1000, 'rad_vet/dbg_poison':
                            'nan'}, ranks=2, restart=os.path.relpath(
                                sorted(vett.glob_rst(a))[1], os.path.join(c.dir, 'x')))
    for x in vett.glob_rst(a):
        os.remove(x)
    log = open(os.path.join(a, 'run.log')).read()
    fin = all(np.isfinite(vett.last_bin(d, 'vet')['vet_e']).all() for d in (a, b, p, r))

    def df(x, y, q=False):
        return vett.compare_dirs(x, y, last_only=q)[1]
    return dict(finite=int(fin), retries=log.count('DT_RETRY cycle=4 '),
                moves=len(re.findall(r'CLEAN ray cut cycle 4 shell', log)),
                diff_poison=df(a, b), diff_ranks=df(a, p), diff_restart=df(a, r, True),
                diff_stage1=df(s, g), dE=df(s, a))


def t_trk_room(c):
    """tracks: what the ranks send lies in shared memory (TrkData::rv), one user after the
    other.  ray_retry's front in 2 x 2 MeshBlocks, turning gas (the source with velocities),
    the lines made anew with every move of the cut (moves: how often), 24 steps, stored and
    static light on 1, 2 and 4 ranks: with NaN in that memory whenever a user is done
    (dbg_poison) as without, bitwise (old3_r1, ..)."""
    o = dict(FOOT, **{
        'mesh/use_polar_boundary': 'false', 'mesh/f_stretch_r': -np.log(5.0/3.0),
        'mesh/nx1': 32, 'meshblock/nx1': 32, 'meshblock/nx2': 16, 'meshblock/nx3': 16,
        'rad_vet/verbose': 1, 'rad_vet/kappa_s': 0.3, 'rad_vet/ray_cut_pad': 1,
        'rad_vet/implicit_ebath_x1max': 3.0, 'rad_vet/implicit_cfl': 5, 'time/nlim': 24,
        'time/evolution': 'kinematic', 'hydro/rsolver': 'advect',
        'rad_vet/gas_feedback': 'true', 'problem/gas_rot': 0.01,
        'rad_vet/ray_trk': 'true', 'rad_vet/ray_trk_ang': 0.3})
    out, fin = {}, True
    for old in (3, 0):
        k = dict(o, **{'rad_vet/ray_trk_old': old})
        a = c.run('bath_uniform.athinput', 'old%d' % old, k)
        fin = fin and np.isfinite(vett.last_bin(a, 'vet')['vet_e']).all()
        log = open(os.path.join(a, 'run.log')).read()
        out['moves%d' % old] = len(re.findall(r'CLEAN ray TD re-make cycle .*new lines', log))
        for r in (1, 2, 4):
            b = c.run('bath_uniform.athinput', 'old%d_nan%d' % (old, r),
                      dict(k, **{'rad_vet/dbg_poison': 'nan'}), ranks=r)
            out['old%d_r%d' % (old, r)] = vett.compare_dirs(a, b)[1]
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
         c.run('shell_cs.athinput', 'r%d' % n, dict(o, **{'problem/gas_rot': g})),
         'vet')[-1])]) for n, g in ((0, 0.0), (1, 0.1))]
    return dict(de=float(np.abs(e[1] - e[0]).max()/6.25e-6))


def t_init_flux_cs(c):
    """the cubed-sphere shell in the moving radiative equilibrium of a solid-body
    rotation (rad_eq_boost: F = (4/3) v E, tangential), one cycle: uniform E, so F stays.
    df: max |F_end - F_0|/max |F_0| of the cells' F (frame of y), no absorption;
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
    for tag, q in (('df', {}), ('df_thick', {'rad_vet/kappa_p': 1000,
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
    every geometry since 99cebbfcd), not c E g at either share, so the two runs differ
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


def t_ray_clamp(c):
    """a cubed-sphere shell of 4 radial cells, whose near-tangent rays reach beyond the
    lateral band: it must stop (a clamped read, or under the overlap foot a donor
    beyond the band, is fatal), with the fixed
    set, and with the rotating one through ring (its sweeps made no such check)."""
    o = {'mesh/nx1': 4, 'meshblock/nx1': 4, 'time/nlim': 2, 'rad_vet/advect_face': 'mean'}
    ring = {'rad_vet/vet_gd_rotate_dt': 0.5}
    out = {}
    for tag, q in (('fixed', {}), ('ring', ring)):
        try:
            c.run('shell_cs.athinput', tag, dict(o, **q))
            out['fatal_' + tag] = 0
        except RuntimeError:
            log = open(os.path.join(c.dir, tag, 'run.log')).read()
            out['fatal_' + tag] = int('FATAL' in log and (
                'clamped lateral reads' in log or 'is beyond the band' in log))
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
    dt = {}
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
        if diff == 'phase':
            o['hydro/rad_signal_speed_phase'] = 'true'
        else:
            o['hydro/rad_signal_speed_phase'] = 'false'
        o.update({'rad_vet/kappa_' + s: kap for s in 'pef'})
        o.update({'problem/' + kk: v for kk, v in eig.items()})
        d = c.run('wave_cart.athinput', tag, o)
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
# phi mirror symmetry on narrow wedges (vet_gd_wall_sym)

def t_wedge_sym(c):
    """the closed shell at rest and spherically symmetric (no rotation, no lateral mode)
    on phi wedges with the production Gauss-Legendre 7 x 18 set (azimuthal period 20 deg):
    a 20-deg wedge (exact phi-wall maps) and narrow 3.7 and 7.3 deg wedges, the walls
    mirror-paired (vet_gd_wall_sym, on with the wall interpolation); the wedge-mean F_phi
    must vanish: fphi = max over the 9 dumps
    (cycles 0 .. 8) of |sum F3| / sum |F1|, fphi_ng = max of |sum F3| / sum |F3| (net to
    gross; one sample swings with the solver settings).  The narrow wedge without the wall
    interpolation must stop with the wedge FATAL.
    The same shell made theta-periodic (20 deg wedge), vet_gd_theta_seam_sym: the seam
    face from both sides (the equatorial mirror), fth = |sum F_theta| / sum |F_r|; without
    the wall interpolation it must stop with the theta-image FATAL.  fth_rot: the
    theta-periodic 30 deg wedge with GL 11 x 12 (odd nmu: every ring pairs with its
    equatorial mirror) turning about z with the production rotation stack of
    vet_gd_rotate_dt (EMA ring, cross-fade), both seam forms (fth, fth_rot and their _ng
    as fphi); GL 10 x 12 staggered (even nmu, no mirror) must stop with the mirror FATAL
    (rot_fatal)."""
    o = {'time/nlim': 8, 'problem/gas_rot': 0.0, 'problem/lat_amp': 0.0,
         'rad_vet/vet_gd_gl_nmu': 7, 'rad_vet/vet_gd_gl_nphi': 18,
         'rad_vet/vet_gd_gl_stagger': 'true', 'output1/dcycle': 1}
    out = {'fphi': [], 'fphi_ng': [], 'warnings': 0}

    def fmax(d, f):   # max over the dumps of |sum f| / sum |F1| and |sum f| / sum |f|
        s = [(abs(m[f].sum()), np.abs(m[f]).sum(), np.abs(m['vet_f1']).sum())
             for m in map(vett.read_bin, vett.bins(d, 'vet'))]
        return (float(max(a/(r or 1.0) for a, g, r in s)),
                float(max(a/(g or 1.0) for a, g, r in s)))
    for tag, w in (('w20', np.pi/9), ('w3.7', 0.064), ('w7.3', 0.128)):
        d = c.run('shell_sp.athinput', tag, dict(o, **{'mesh/x3max': w}))
        for k, v in zip(('fphi', 'fphi_ng'), fmax(d, 'vet_f3')):
            out[k].append(v)
        out['warnings'] += warn(d)
    th = dict(o, **{'mesh/x3max': np.pi/9, 'mesh/ix2_bc': 'periodic',
                    'mesh/ox2_bc': 'periodic'})
    d = c.run('shell_sp.athinput', 'th20', th)
    out['fth'], out['fth_ng'] = fmax(d, 'vet_f2')
    out['warnings'] += warn(d)
    r = dict(th, **{'mesh/x3max': np.pi/6, 'rad_vet/vet_gd_gl_nphi': 12,
                    'rad_vet/vet_gd_rotate_dt': 2.0,
                    # (tight solves: at the default tolerance the iterate is mirror-
                    # symmetric only to the time error, and the turning set carries that
                    # seed on)
                    **TIGHT})
    d = c.run('shell_sp.athinput', 'th30rot', dict(r, **{'rad_vet/vet_gd_gl_nmu': 11}))
    out['fth_rot'], out['fth_rot_ng'] = fmax(d, 'vet_f2')
    out['warnings'] += warn(d)
    try:
        c.run('shell_sp.athinput', 'th30rot_even',
              dict(r, **{'rad_vet/vet_gd_gl_nmu': 10}))
        out['rot_fatal'] = 0
    except RuntimeError:
        log = open(os.path.join(c.dir, 'th30rot_even', 'run.log')).read()
        out['rot_fatal'] = int('not mirror-symmetric' in log and 'FATAL' in log)
    return out


# ---------------------------------------------------------------------------------------
# floors with a general EOS: the floor energy is paid from the radiation

def t_floor_pay(c):
    """the closed shell with hydro/eos = general (cgs units = code units) and a
    temperature floor just above the gas temperature, so the floor raises T in most cells
    every cycle; hydro/floor_pay = rad_column pays that energy from the radiation of the
    same column.  dE: total-energy drift from t = 0 (the initial conversion's floor energy
    is paid before the t = 0 output; dE0 = the t = 0 -> 1 step alone); paid / unpaid:
    floor energy over the run (floor_audit).  The ekin run: hydro/floor_from_ekin = true
    with a velocity ceiling below the shell's speeds (vceil 1.2e-2): the ceiling's kinetic
    energy becomes heat, phi momentum kept (L_z): ekin_dE, ekin_dM, ekin_dLz as
    conservation_sp.  worst_lines / worst_bitwise: the same run with
    hydro/floor_audit_worst prints its cells and leaves the history bitwise."""
    g = {'hydro/eos': 'general', 'units/length_cgs': 1.0, 'units/mass_cgs': 1.0,
         'units/time_cgs': 1.0}
    d = c.run('shell_sp.athinput', 'run', dict(g, **{
        'hydro/tfloor': 1.00001e-4, 'hydro/floor_pay': 'rad_column',
        'hydro/floor_pay_skip': 'true', 'hydro/dfloor_flux_limit': 'true',
        'hydro/floor_audit': 1}))
    u = os.path.join(d, 'sp.user.hst')
    e = hst_col(u, 'Eg') + hst_col(u, 'Er')
    log = open(os.path.join(d, 'run.log')).read()
    pay = [[float(x) for x in m] for m in
           re.findall(r'floor_audit cycle \d+ pay: paid (\S+) unpaid (\S+)', log)]
    out = dict(dE=rel_drift(e), dE0=float(abs(e[1] - e[0])/e[0]),
               paid=sum(p[0] for p in pay), unpaid=sum(p[1] for p in pay),
               warnings=vett.warnings(log))
    o = dict(g, **{'hydro/tfloor': 1.00001e-4, 'hydro/floor_pay': 'rad_column',
                   'hydro/floor_pay_skip': 'true', 'hydro/dfloor_flux_limit': 'true',
                   'hydro/floor_audit': 1, 'hydro/floor_audit_worst': 'true'})
    dw = c.run('shell_sp.athinput', 'worst', o)
    out['worst_lines'] = open(os.path.join(dw, 'run.log')
                              ).read().count('floor_audit_worst')
    out['worst_bitwise'] = all(open(os.path.join(d, f), 'rb').read() ==
                               open(os.path.join(dw, f), 'rb').read()
                               for f in ('sp.user.hst', 'sp.hydro.hst'))
    # floor_from_ekin holds cells at e(rho, tfloor) to round-off: FOFC's flag of such a
    # cell and of its ghost image must agree across the phi wrap (fofc_flag_exchange)
    d = c.run('shell_sp.athinput', 'ekin_floor', dict(g, **{
        'hydro/tfloor': 1.00001e-4, 'hydro/floor_pay': 'rad_column', 'time/nlim': 100,
        'time/tlim': 1e9, 'hydro/floor_pay_skip': 'true',
        'hydro/dfloor_flux_limit': 'true', 'hydro/floor_from_ekin': 'true'}))
    u = os.path.join(d, 'sp.user.hst')
    e = hst_col(u, 'Eg') + hst_col(u, 'Er')
    out['ekin_floor_dE'] = rel_drift(e)
    out['ekin_floor_dM'] = rel_drift(hst_col(os.path.join(d, 'sp.hydro.hst'), 'mass'))
    # Cartesian, periodic: the ghost's phi_hat (the L_z part floor_from_ekin keeps) is its
    # owner's across the wrap: mass exact
    d = c.run('wave_cart.athinput', 'ekin_cart', dict(g, **{
        'mesh/nx1': 32, 'meshblock/nx1': 32, 'mesh/nx2': 8, 'meshblock/nx2': 8,
        'mesh/x2max': 0.25, 'time/nlim': 30, 'time/tlim': 1e9, 'hydro/tfloor': 1.0001,
        'hydro/floor_from_ekin': 'true', 'rad_vet/vet_x1_npass': 60,
        'mesh/layout_invariant_mode': 'block', 'output9/file_type': 'hst',
        'output9/dt': 1e-12, 'output9/data_format': '%24.16e'}))
    out['ekin_cart_dM'] = rel_drift(hst_col(os.path.join(d, 'rw.hydro.hst'), 'mass'))
    d = c.run('shell_sp.athinput', 'ekin', dict(g, **{
        'time/nlim': 16, 'hydro/floor_from_ekin': 'true', 'hydro/vceil': 1.2e-2}))
    out.update({'ekin_' + k: v for k, v in am_budget(d, 'sp').items() if k != 'dLz_gr'})
    out['warnings'] += warn(d)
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
    for t, w, k in (('ekin', 'x3', ek), ('both', 'x3', dict(ek, **vc)),
                    ('vceil', 'xyz', dict(vc, **{'hydro/floor_audit': 1})),
                    ('exch0', 'x3', hot), ('exch', 'x3', dict(ek, **hot))):
        d = c.run('wave_cart.athinput', t, dict(
            o, **dict(k, **{'problem/radwave_dir': w})))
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
    o = dict(g, **{'hydro/floor_from_ekin': 'true', 'output2/variable': 'hydro_u',
                   'time/nlim': 1, 'problem/gas_rho': 1.0, 'problem/gas_temp': 0.5,
                   'problem/e_out': 1.0, 'problem/r0': 2.0, 'problem/width': 0.3,
                   'problem/gas_rot': 0.3, 'problem/gas_vr': 0.2,
                   'problem/lat_amp': 0.0, 'mesh/x1max': 3.0})
    for m, deck in (('sp', 'shell_sp.athinput'), ('cs', 'shell_cs.athinput')):
        p = []
        for v in (0.0, 0.5):
            d = c.run(deck, '%s_%g' % (m, v), dict(o, **{'hydro/vceil': v}, **(
                {'problem/rho_lat_amp': 0.0} if m == 'cs' else {})))   # (read on cs only)
            s = 0.0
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
    o = dict(LZ_KEYS, **{'hydro/tfloor': 1.00001e-4})
    same = lambda a, b: int(len(a) > 0 and a == b)  # noqa: E731
    restart_pair(c, 'shell_sp.athinput', 16, 8, o)
    a, b = [{k: v[0] for k, v in floormom(os.path.join(c.dir, t)).items() if k >= 8}
            for t in ('straight', 'restarted')]
    out['restart'] = same(a, b)
    q = dict(o, **{'time/nlim': 16, 'time/dt_retry': 'true'})
    a, b = [{k: v[0] for k, v in floormom(c.run('shell_sp.athinput', t, r)).items()}
            for t, r in (('r_straight', q),
                         ('r_retry1', dict(q, **{'time/dt_retry_force_cycle': 4,
                                                 'time/dt_retry_force_fac': 1.0})))]
    out['retry'] = same(a, b)
    q = dict(o, **{'time/nlim': 8, 'mesh/nghost': 3, 'mesh/nx2': 16, 'mesh/nx3': 16,
                   'meshblock/nx2': 16, 'meshblock/nx3': 16,
                   'rad_vet/vet_gd_theta_wall': 'mirror'})
    a, b = [{k: v[0] for k, v in floormom(c.run('shell_sp.athinput', t, r)).items()}
            for t, r in (('mb1', q), ('mb1x2', dict(q, **{'meshblock/nx3': 8})))]
    out['layout'] = same(a, b)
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
         'problem/gas_rot_axis': '1.0,2.0,3.0'}
    deck = os.path.join(c.dir, 'mhd.athinput')
    with open(os.path.join(DECKS, 'shell_cs.athinput')) as f, open(deck, 'w') as g:
        g.write(f.read().replace('<hydro>', '<mhd>').replace('hydro_u', 'mhd_u_bcc'))
    u = []
    for dk, b, w in (('shell_cs.athinput', 'hydro', 'hydro_u'),
                     (deck, 'mhd', 'mhd_u_bcc')):
        k = dict(p, **{b + '/' + q: v for q, v in o.items()})
        u.append(vett.last_bin(c.run(dk, b, dict(k, **{'time/nlim': 1})), w))
        kb = dict(k, **{'time/tlim': 0.014, b + '/dfloor_keep_velocity': 'false',
                        'problem/b_azi': 0.03, 'problem/b_azi_axis': '2.0,-1.0,1.0'})
        u += [vett.last_bin(c.run(dk, b + '_lim_' + v, dict(kb, **{
            b + '/dfloor_flux_limit': v})), w) for v in ('true', 'false')]
    q = ('mom2', 'mom3')
    kb.update({'mesh/nx2': 16, 'mesh/nx3': 16, 'meshblock/nx2': 16, 'meshblock/nx3': 16,
               'time/nlim': 8, 'time/tlim': 1e30, 'mhd/rsolver': 'hlld',
               'output4/file_type': 'bin', 'output4/variable': 'mhd_divb',
               'output4/bin_double': 'true', 'output4/dt': 1e30})
    x = np.array([[w[v] for v in q] for w in u])/np.abs(u[0]['mom2']).max()
    return dict(dm=float(np.sqrt(((x[3] - x[0])**2).mean())),
                dmB=float(np.sqrt(((x[4] - x[5] - x[1] + x[2])**2).mean())),
                **mhd_budgets(c, deck, 'cs', kb))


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
    for m, deck in (('sp', 'shell_sp.athinput'), ('cs', 'shell_cs.athinput')):
        a = phys_velocity(c.run(deck, m + '_free', dict(o, **{'hydro/vceil': 0.0})),
                          m == 'cs')
        b = phys_velocity(c.run(deck, m + '_ceil', dict(o, **{'hydro/vceil': vc})),
                          m == 'cs')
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
            c.run(deck + '.athinput', t, dict(o, **k))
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
        c.run('shell_sp.athinput', 'rm_stored', go, restart=old)
        out['rm_stored'] = 0
    except RuntimeError:
        out['rm_stored'] = int('the key was removed' in open(os.path.join(
            c.dir, 'rm_stored', 'run.log')).read())
    p = os.path.join(c.dir, 'rm_false.athinput')
    vett.make_deck(os.path.join(DECKS, 'shell_sp.athinput'), p,
                   {'rad_vet/clean_retry_budget': 'false'})
    try:
        c.run('shell_sp.athinput', 'rm_fatal', go, restart=old, args=['-i', p])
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
    for t, deck, o in runs:
        d = c.run(deck, t, o)
        L = pledger(d)
        out[t + '_end'] = rel(L, 'END')
        for k in ('ntel', 'src', 'rad', 'cut', 'fwb', 'flr', 'mrg', 'gap'):
            out['%s_%s' % (t, k)] = rel(L, k)
        out[t + '_ncyc'] = len(L)
        w += warn(d)
    b = c.run('shell_sp.athinput', 'sp_off', {'time/nlim': n})
    a = os.path.join(c.dir, 'sp')
    mx = max(vett._bin_diff(fa, fb)[0]
             for fa, fb in vett.pairs(vett.bins(a), vett.bins(b)))
    (la, ha), (lb, hb) = vett.read_hst(vett.hsts(a)[-1]), vett.read_hst(vett.hsts(b)[-1])
    mx = max(mx, float(vett.absdiff(ha[:, :len(lb)], hb).max()) if la[:len(lb)] == lb
             else np.inf)
    out['hst_cols'] = int('Pr_tot' in la and 'Pr_gap' in la)
    out['bitwise'] = mx
    lz = c.run('shell_sp.athinput', 'sp_lz', {'time/nlim': n,
                                              'hydro/p_ledger_lz': 'true'})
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
    # (4 + 4 against 8: the lines)
    os.makedirs(os.path.join(c.dir, 'rst'), exist_ok=True)
    sub = copy.copy(c)
    sub.dir = os.path.join(c.dir, 'rst')
    out['restart_hst'] = restart_pair(sub, 'shell_sp.athinput', n, n//2,
                                      {'hydro/p_ledger': 'true'})['maxdiff']
    pl = lambda d: re.findall(  # noqa: E731
        r'CLEAN PLEDGER cycle (\d+) (.*)',
        open(os.path.join(sub.dir, d, 'run.log')).read())
    st = dict(pl('straight'))
    out['restart_lines'] = sum(st.get(k) != v for k, v in pl('restarted'))
    sub.dir = os.path.join(c.dir, 'rst_lz')
    os.makedirs(sub.dir, exist_ok=True)
    out['lz_restart_hst'] = restart_pair(sub, 'shell_sp.athinput', n, n//2, {
        'hydro/p_ledger_lz': 'true'})['maxdiff']
    pz = lambda d: re.findall(  # noqa: E731
        r'CLEAN LZLEDGER cycle (\d+) (.*)',
        open(os.path.join(sub.dir, d, 'run.log')).read())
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
           'rad_vet/ray_fvc': 'true', 'rad_vet/verbose': 1}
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


def beams_exact(d, ns=16):
    """cell averages (ns x ns sub-samples) of straight beams entering at x1min, x2
    periodic"""
    p, (x1, x2, _) = mesh_of(d), vett.cell_centres(d)
    x1a, x2a = float(p['x1min']), float(p['x2min'])
    L = float(p['x2max']) - x2a
    o = (np.arange(ns) + 0.5)/ns - 0.5
    xs, ys = (x1[:, None] + o*(x1[1] - x1[0])
              ).ravel(), (x2[:, None] + o*(x2[1] - x2[0])).ravel()
    E = np.zeros((len(x2), len(x1)))
    for e, ang, y0, y1 in beam_list(d):
        y = (ys[:, None] - (xs[None, :] - x1a)*np.tan(np.radians(ang)) - y0) % L
        E += e*(y < y1 - y0).reshape(len(x2), ns, len(x1), ns).mean(axis=(1, 3))
    return E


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


def t_idort_beams_mb(c):
    """the beams on 4 MeshBlocks against 1 MeshBlock: along x2 in tile mode (identical),
    along x1 in block mode with <mesh>/layout_tile_x1 64 in both runs (identical: the
    solve's x1 tiles do not depend on the split)."""
    t = {'mesh/layout_invariant_mode': 'tile', 'mesh/layout_tile': 16}
    bl = {'mesh/layout_invariant_mode': 'block', 'mesh/layout_tile_x1': 64}
    a, b = c.run('idort_beams.athinput', 'tile1', t), c.run(
        'idort_beams.athinput', 'block1', bl)
    x2 = c.run('idort_beams.athinput', 'tile4x2', dict(t, **{'meshblock/nx2': 16}))
    x1 = c.run('idort_beams.athinput', 'block4x1', dict(bl, **{'meshblock/nx1': 64}))
    return dict(maxdiff_tile_x2=vett.compare_dirs(a, x2)[1],
                maxdiff_block_x1=vett.compare_dirs(b, x1)[1])


def t_x1_blocks_sp(c):
    """several MeshBlocks along x1 on the spherical-polar shell (the ray sweep level by
    level, ScX1Hand; the reflecting top's remainder handed down), <mesh>/layout_tile_x1
    8: 1, 2 and 4 MeshBlocks along x1 bitwise (maxdiff_x1: the solve's x1 tiles, their
    F-line joins and sums do not depend on the split); 2 along x1 on 1 and 2 ranks
    bitwise (maxdiff_ranks); 4 along x1 straight vs a restart after 2 of 4 cycles
    bitwise (maxdiff_restart); an open top, thick enough for the ray cut, 1 vs 2 and 4
    along x1, 4 on 2 ranks and 4 restarted bitwise (maxdiff_x1_open; ray_cut_shell the
    cut of the 1 MeshBlock run), and again with ray_cut_err = 1e-4 (maxdiff_x1_err,
    ray_cut_shell_err); no CLEAN WARNING."""
    o = {'time/nlim': 4, 'mesh/layout_tile': None, 'mesh/layout_tile_x1': 8,
         'meshblock/nx1': 16}
    a = c.run('shell_sp.athinput', 'r1', dict(o, **{'meshblock/nx1': 32}))
    b = c.run('shell_sp.athinput', 'r2', o)
    b2 = c.run('shell_sp.athinput', 'r2_np2', o, ranks=2)
    b4 = c.run('shell_sp.athinput', 'r4', dict(o, **{'meshblock/nx1': 8}))
    out = {'maxdiff_ranks': vett.compare_dirs(b, b2)[1],
           'maxdiff_x1': max(vett.compare_dirs(a, b)[1], vett.compare_dirs(a, b4)[1])}
    out['maxdiff_restart'] = restart_pair(c, 'shell_sp.athinput', 4, 2,
                                          dict(o, **{'meshblock/nx1': 8}))['maxdiff']
    # an open top, scattering enough for the ray cut: 1 vs 2 and 4 MeshBlocks along x1
    # bitwise (maxdiff_x1_open), the cut shell of the 1 MeshBlock run (ray_cut_shell)
    # (tau 1.2 per cell, the gradient test off: the cut 9 cells below the top, across a
    # level boundary on 4 MeshBlocks)
    p = dict(o, **{'rad_vet/implicit_bc_x1max': 'marshak', 'rad_vet/kappa_s': 0.096,
                   'rad_vet/ray_cut_r': 1.0, 'rad_vet/verbose': 1})
    a = c.run('shell_sp.athinput', 'o1', dict(p, **{'meshblock/nx1': 32}))
    out['maxdiff_x1_open'] = max(
        vett.compare_dirs(a, c.run('shell_sp.athinput', 'o2', p))[1],
        vett.compare_dirs(a, c.run('shell_sp.athinput', 'o4',
                                   dict(p, **{'meshblock/nx1': 8})))[1])
    p4 = dict(p, **{'meshblock/nx1': 8})
    out['maxdiff_x1_open'] = max(out['maxdiff_x1_open'], vett.compare_dirs(
        a, c.run('shell_sp.athinput', 'o4_np2', p4, ranks=2))[1],
        restart_pair(c, 'shell_sp.athinput', 4, 2, p4)['maxdiff'])
    cuts = re.findall(r'CLEAN ray cut cycle \d+ shell -?\d+ -> (\d+)',
                      open(os.path.join(a, 'run.log')).read())
    out['ray_cut_shell'] = int(cuts[-1]) if cuts else 0
    # the same with ray_cut_err = 1e-4 (sums over a shell): 1 MeshBlock vs 4 along
    # x1 and 2 along phi on 4 ranks, straight and restarted (tau 50 per cell: the cut moves
    # with the light, through three MeshBlocks; 8 x 8 tiles)
    p = dict(p, **{'rad_vet/ray_cut_r': None, 'rad_vet/ray_cut_err': 1e-4,
                   'rad_vet/kappa_s': 4.0, 'mesh/nx3': 16, 'meshblock/nx3': 16,
                   'mesh/layout_tile': 8})
    a = c.run('shell_sp.athinput', 'e1', dict(p, **{'meshblock/nx1': 32}))
    p = dict(p, **{'meshblock/nx1': 8, 'meshblock/nx3': 8})
    out['maxdiff_x1_err'] = max(
        vett.compare_dirs(a, c.run('shell_sp.athinput', 'e8_np4', p, ranks=4))[1],
        restart_pair(c, 'shell_sp.athinput', 4, 2, p, sub='err_')['maxdiff'])
    cuts = re.findall(r'CLEAN ray cut cycle \d+ shell -?\d+ -> (\d+)',
                      open(os.path.join(a, 'run.log')).read())
    out['ray_cut_shell_err'] = int(cuts[-1]) if cuts else 0
    out['warnings'] = warn(b, b2, b4)
    return out


def t_x1_blocks_cs(c):
    """several MeshBlocks along x1 on the cubed-sphere shell (the cs ray sweep level by
    level, ScX1Hand; the dense band: no compact lists, no band ring), layout_tile_x1 8: 1
    and 2 MeshBlocks along x1 bitwise (maxdiff_x1); 2 along x1 on 1, 2 and 4 ranks bitwise
    (maxdiff_ranks); restart bitwise (maxdiff_restart); an open top, thick enough for the
    ray cut, 1 vs 2 along x1 and 2 on 4 ranks bitwise (maxdiff_x1_open; ray_cut_shell the
    cut of the 1 MeshBlock run), and with ray_cut_err = 1e-4, 2 on 4 ranks and restarted
    (maxdiff_x1_err, ray_cut_shell_err); vet_gd_band_ring = true with 2 along x1 is FATAL
    (fatal_ring); no CLEAN WARNING."""
    o = {'time/nlim': 4, 'mesh/layout_tile': None, 'mesh/layout_tile_x1': 8,
         'meshblock/nx1': 8}
    out, runs = {}, []
    for tag, q in (('', {}),):
        a = c.run('shell_cs.athinput', 'r1' + tag,
                  dict(o, **dict(q, **{'meshblock/nx1': 16})))
        b = c.run('shell_cs.athinput', 'r2' + tag, dict(o, **q))
        out['maxdiff_x1' + tag] = vett.compare_dirs(a, b)[1]
        runs += [b]
    out['maxdiff_ranks'] = max(vett.compare_dirs(runs[0], c.run(
        'shell_cs.athinput', 'r2_np%d' % n, o, ranks=n))[1] for n in (2, 4))
    out['maxdiff_restart'] = restart_pair(c, 'shell_cs.athinput', 4, 2, o)['maxdiff']
    # (tau >= 1.6 per cell, the gradient test off: the cut 10 optical depths below the
    # top)
    p = dict(o, **{'rad_vet/implicit_bc_x1max': 'marshak', 'rad_vet/ray_cut_r': 1.0,
                   'rad_vet/verbose': 1})
    a = c.run('shell_cs.athinput', 'o1', dict(p, **{'meshblock/nx1': 16}))
    out['maxdiff_x1_open'] = max(
        vett.compare_dirs(a, c.run('shell_cs.athinput', 'o2', p))[1],
        vett.compare_dirs(a, c.run('shell_cs.athinput', 'o2_np4', p, ranks=4))[1])
    cuts = re.findall(r'CLEAN ray cut cycle \d+ shell -?\d+ -> (\d+)',
                      open(os.path.join(a, 'run.log')).read())
    out['ray_cut_shell'] = int(cuts[-1]) if cuts else 0
    # the same with ray_cut_err = 1e-4 (sums over a shell; 10 times the opacity and a tenth
    # of the gas' speed: at the deck's v/c = .03 the limit's error is above 1e-4 everywhere)
    p = dict(p, **{'rad_vet/ray_cut_r': None, 'rad_vet/ray_cut_err': 1e-4,
                   'rad_vet/kappa_s': 200.0, 'problem/gas_rot': 0.03,
                   'problem/gas_vr': 0.02})
    a = c.run('shell_cs.athinput', 'e1', dict(p, **{'meshblock/nx1': 16}))
    out['maxdiff_x1_err'] = max(
        vett.compare_dirs(a, c.run('shell_cs.athinput', 'e2_np4', p, ranks=4))[1],
        restart_pair(c, 'shell_cs.athinput', 4, 2, p, sub='err_')['maxdiff'])
    cuts = re.findall(r'CLEAN ray cut cycle \d+ shell -?\d+ -> (\d+)',
                      open(os.path.join(a, 'run.log')).read())
    out['ray_cut_shell_err'] = int(cuts[-1]) if cuts else 0
    try:
        c.run('shell_cs.athinput', 'ring', dict(o, **{'rad_vet/vet_gd_band_ring': 'true',
                                                      'time/nlim': 1}))
        out['fatal_ring'] = 0
    except RuntimeError:
        log = open(os.path.join(c.dir, 'ring', 'run.log')).read()
        out['fatal_ring'] = int('vet_gd_band_ring' in log and 'FATAL' in log)
    out['warnings'] = warn(*runs)
    return out


def t_x1_blocks_cart(c):
    """several MeshBlocks along x1 on a Cartesian mesh, <mesh>/layout_tile_x1: the open
    shadow (140 x 80, 16 x 16 lateral tiles, L 35) on 1, 2, 4 MeshBlocks along x1, 4
    cycles, bitwise (maxdiff_x1); its 2 MeshBlocks on 2 ranks bitwise (maxdiff_ranks); the
    periodic radwave (128 x 4, L 32; the periodic x1 sweep at a fixed vet_x1_npass 16) the
    same (maxdiff_x1_per, maxdiff_ranks_per); an unset layout_tile_x1 with 2 MeshBlocks
    along x1 is FATAL (fatal_unset); no CLEAN WARNING."""
    out, runs = {}, []
    arms = (('', 'rad_shadow.athinput', 'sh', 140, {'mesh/layout_tile_x1': 35}),
            ('_per', 'wave_cart.athinput', 'rw', 128,
             {'mesh/layout_tile_x1': 32, 'rad_vet/vet_x1_npass': 16,
              'rad_vet/vet_x1_ptol': 0.0}))
    for tag, deck, nm, n1, ko in arms:
        o = dict({'time/nlim': 4, 'time/tlim': 1e30}, **ko)
        r = [c.run(deck, '%s%d' % (nm, k), dict(o, **{'meshblock/nx1': n1//k}))
             for k in (1, 2, 4)]
        out['maxdiff_x1' + tag] = max(vett.compare_dirs(r[0], r[1])[1],
                                      vett.compare_dirs(r[0], r[2])[1])
        s2 = c.run(deck, nm + '2_np2', dict(o, **{'meshblock/nx1': n1//2}), ranks=2)
        out['maxdiff_ranks' + tag] = vett.compare_dirs(r[1], s2)[1]
        runs += r + [s2]
    u = {'time/nlim': 1, 'time/tlim': 1e30, 'meshblock/nx1': 70}
    try:
        c.run('rad_shadow.athinput', 'unset', u)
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


def t_idort_shadow_gd(c):
    """as idort_shadow_gl with vet_sc_set = gd: the global set of the curved meshes
    (default geodesic 4, 162 rays) with its pole on x1, on the Cartesian mesh"""
    d = c.run('idort_shadow_gl.athinput', 'run', {'rad_vet/vet_sc_set': 'gd'})
    n = re.search(r'vet_sc_set = gd: (\d+) rays', open(os.path.join(d, 'run.log')).read())
    return dict(L1=l1(vett.last_bin(d, 'vet')['vet_e'][0], shadow_exact(d)),
                nray=int(n.group(1)) if n else 0)


def t_idort_cylinder(c):
    """homogeneous emitting cylinder: E inside and outside, the energy flux Phi_x
    (vet_phi1) and the face momentum F_x (vet_f1, FH_out) outside, along y = 0 against the
    exact transport solution (ref/idort_cylinder_exact.npz, x > 0).  Rotation on, as
    production (vet_gd_rotate_dt auto); the fixed set is ~20 % off (E_out 0.0122 vs
    0.0102)."""
    d = c.run('idort_cylinder.athinput', 'run', {'rad_vet/vet_gd_rotate_dt': 'auto'})
    m, (x1, x2, _) = vett.last_bin(d, 'vet'), vett.cell_centres(d)
    cl = float(vett.parse_deck_text(open(os.path.join(d, 'in.athinput')).read())
               ['rad_vet']['c_light'])
    ex = np.load(os.path.join(HERE, 'ref', 'idort_cylinder_exact.npz'))
    j, s = np.argsort(np.abs(x2))[:2], x1 > 0          # the two rows next to y = 0
    E, F, H = (m[v][0][j].mean(axis=0)[s] for v in ('vet_e', 'vet_phi1', 'vet_f1'))
    i, o = ex['x'] < 1.0, ex['x'] > 1.05
    return dict(E_in=l1(E[i], ex['E'][i]), E_out=l1(E[o], ex['E'][o]),
                F_out=l1(F[o]/cl, ex['F'][o]), FH_out=l1(H[o]/cl, ex['F'][o]))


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
    (Erise: largest increase / E_b), and the front x_f (T_gas = T_b / 2) at t = 200."""
    d = c.run('rad_marshak.athinput', 'run')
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
    exchanged, x2 against x3 (_23) and x1 against x2 (_12).  _12 is reported only until
    the Cartesian rays' x1-only path (slab sweep along x1, donor lat(); SPACEORD |
    FLUXCPP's ray face work) is fixed: then it becomes a gate at round-off as _23 (COORD
    12-13)."""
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


def t_advect_pulse(c):
    """advecting radiation pulse (dynamic diffusion): the pulse moving at v against the
    same pulse at rest, shifted by v t (periodic): L1 = sum |T_v(x + v t) - T_0(x)| /
    sum |T_0 - T_bg| of the gas temperature at each dump (0.6e-6 s apart)."""
    a = c.run('rad_advect_pulse.athinput', 'moving')
    b = c.run('rad_advect_pulse.athinput', 'rest', {'problem/pulse_v': 0.0})
    p = vett.parse_deck_text(open(os.path.join(a, 'in.athinput')).read())
    v, Tbg = float(p['problem']['pulse_v']), float(p['problem']['pulse_t0'])
    x = vett.cell_centres(a)[0]
    L = float(p['mesh']['x1max']) - float(p['mesh']['x1min'])
    out = {'L1': [], 'warnings': warn(a) + warn(b)}
    for fa, fb in list(vett.pairs(vett.bins(a, 'hydro_w'), vett.bins(b, 'hydro_w')))[1:]:
        ha, hb = vett.read_bin(fa), vett.read_bin(fb)
        Ta, Tb = [x1prof(h, 'eint')/x1prof(h, 'dens')*2.0/3.0 for h in (ha, hb)]
        Ts = np.interp(x + v*ha['time'], x, Ta, period=L)
        out['L1'].append(float(np.abs(Ts - Tb).sum()/np.abs(Tb - Tbg).sum()))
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
    >= 2)."""
    a = c.run('rad_shadow.athinput', 'clump')
    b = c.run('rad_shadow.athinput', 'noclump', {'problem/shadow_ratio': 1.0})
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


def star_run(c, sub, over, ranks=1, restart=None, g='sp'):
    """star_small (sp), or the reduced RSG deck on the cubed sphere, 6 ranks (cs).  A
    star's wall tables must hold their donor sums (vett.WALLS)"""
    d = os.path.join(c.dir, sub)
    os.makedirs(d, exist_ok=True)
    if not os.path.exists(os.path.join(d, 'star3d_data')):
        os.symlink(STAR_DATA, os.path.join(d, 'star3d_data'))
    exe, c.exe = c.exe, c.star
    try:
        deck = 'star_small.athinput' if g == 'sp' else os.path.abspath(
            os.path.join(STAR_DATA, '..', 'star3d_cs_small.athinput'))
        r = c.run('' if restart else deck, sub, over, ranks=6 if g == 'cs' else ranks,
                  restart=restart, env_add={'GPU_MAX_HW_QUEUES': '2'})
        if vett.WALLS in open(os.path.join(r, 'run.log')).read():
            raise RuntimeError('%s: %s' % (sub, vett.WALLS))
        return r
    finally:
        c.exe = exe


def t_star_face_light(c):
    """the light of a coarse stellar surface (the balanced start of star_layer_sp, cells
    about one optical depth deep at tau 1): the largest difference between a cell's flux,
    which drives the gas, and the mean of its two faces' energy flux (r^2 F), relative, at
    optical depths 10 to 0.1; dF_on with rad_vet/ray_slope, dF_off without."""
    keys = {k: None for k in ('star_ic_profile_file', 'star_ic_profile_rho_thr',
                              'star_ic_profile_seed_group', 'star_ic_profile',
                              'star_ic_profile_gext')}
    keys.update({k: 'true' for k in ('star_ic_balance', 'star_ic_aref_share',
                                     'star_ic_balance_ghost', 'star_ic_equil',
                                     'star_ic_equil_last_march', 'star_ic_equil_accel')})
    keys.update({'star_ic_balance_t': 'newton', 'star_ic_balance_pin': 'anchor',
                 'star_ic_equil_maxit': 1})
    out = {}
    for tag, v in (('on', 'true'), ('off', 'false')):
        d = star_run(c, tag, dict({
            'rad_vet/ray_slope': v, 'time/nlim': 1, 'output2/dcycle': 1,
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
        out['dF_' + tag] = float(np.abs(q[(tau[:-1] > 0.1) & (tau[:-1] < 10.0)]).max())
    return out


def t_star_book_prod(c):
    """what m35mms does that the geo tests do not, with the --keys (the books on): the
    star deck (a moving gas's Doppler, a ray cut above shell 0) on 4 MeshBlocks across
    (x2, x3 halves: blocks smaller than the rays' band, the raw band) for 4 steps, on
    1 and 2 ranks, and 2 + 2 steps with a restart.  finite: no NaN; fill: the books'
    volume factors' range in the log within (0.3, 3) (1 if the books are off); ranks,
    restart: the largest difference of the dumps (bitwise: 0)"""
    o = {'time/nlim': 4, 'meshblock/nx2': 4, 'meshblock/nx3': 4, 'mesh/layout_tile': 4,
         'output2/dcycle': 4}
    a = star_run(c, 'one', o)
    b = star_run(c, 'two', o, ranks=2)
    h = star_run(c, 'half', dict(o, **{'time/nlim': 2, 'output9/file_type': 'rst',
                                       'output9/dcycle': 2}))
    r = star_run(c, 'restart', {'time/nlim': 4, 'output9/dcycle': 1000},
                 restart=os.path.abspath(vett.glob_rst(h)[-1]))
    e = vett.last_bin(a, 'vet')['vet_e']
    lo, hi = 1.0e30, -1.0e30
    for d in (a, b, h):
        m = re.findall(r'ray_book_local: the rays fill (\S+) to (\S+) of',
                       open(os.path.join(d, 'run.log')).read())
        for x, y in m:
            lo, hi = min(lo, float(x)), max(hi, float(y))
    if hi < lo:   # (the books off: no fill line)
        lo, hi = 1.0, 1.0
    return {'finite': bool(np.all(np.isfinite(e))), 'fill_lo': lo, 'fill_hi': hi,
            'ranks': vett.compare_dirs(a, b)[1],
            'restart': vett.compare_dirs(a, r, last_only=True)[1]}


def t_star_layer(c, g='sp'):
    """the balanced start (newton at the anchor, the run's own reference force and wall
    ghosts, one round of star_ic_equil on sp) with the damping layer, the star at rest:
    inside the lowest cells, and on sp also in 4 cells attached below the inner wall. v:
    the largest velocity over the sound speed inside the star after 20 cycles (cs: 4),
    L: the largest |L / L_in - 1| over the history (sp: L_mid, at 2.4e12 cm, attached
    also the star's own inner wall, L_r0; cs: L_bot, the gas carries the flux farther
    out); maxdiff: a restart from the middle against the straight run."""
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
                'rad_vet/implicit_flux_x1min': 2.5056527670e13}
        arms = {'in': {'problem/star_damp_head': 'false'}, 'below': head}
    else:
        keys.update({'star_damp_n': 1.0e-6, 'star_seed': 0.0})
        o = {'time/nlim': 4, 'output2/dcycle': 4, 'output3/dcycle': 4,
             'output5/dcycle': 2}
        arms = {'in': {'problem/star_damp_head': 'false'}}
    o.update({'problem/' + k: v for k, v in keys.items()})
    for tag, a in arms.items():
        d = star_run(c, tag, dict(o, **a), g=g)
        rst = os.path.abspath(vett.glob_rst(d)[1])   # (start, middle, end)
        r = star_run(c, tag + '_rst', {'time/nlim': o['time/nlim']}, restart=rst, g=g)
        out['maxdiff_' + tag] = vett.compare_dirs(d, r, last_only=True)[1]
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
        out['warnings'] += warn(d, r)
    return out


def dt_ladder(c, s, hst, zones, out, n=8, ranks=1, tag='', star=False,
              rst_out='output9'):
    """n steps of 0.9 of its last dt from the end state of run s, at dt, dt/2, dt/4, dt/8:
    out gets the mean differences of neighbouring steps over the mean value (err_*) and
    their orders, of v_r, F_r, E and T in the x1 cells of each zone."""
    h = vett.read_hst(glob.glob(os.path.join(s, hst))[0])[1]
    t0, dt, rst = h[-1, 0], 0.9*h[-1, 1], os.path.abspath(vett.glob_rst(s)[-1])
    exe, c.exe = c.exe, c.star if star else c.exe
    ks = (0, 1, 2, 3)   # dt/1 and dt/2 first: their measured wall per step sets the
    # timeouts of dt/4 and dt/8 (n 2^k steps each; 3 x the measured cost + 10 min, at
    # least the default 3600 s: dt/8 of the cubed-sphere column is ~8 x dt/1's 1800 s)
    dirs = ['%sdt%d' % (tag, 2**k) for k in ks]
    for d in dirs:
        os.makedirs(os.path.join(c.dir, d))
        if star:
            os.symlink(STAR_DATA, os.path.join(c.dir, d, 'star3d_data'))

    def spec(k, d, timeout=3600):
        return ('', d, {
            'time/dt_fixed': repr(float(dt/2**k)), 'time/tlim': repr(float(t0 + n*dt)),
            'time/nlim': -1, rst_out + '/dcycle': 1000000},
            {'restart': rst, 'ranks': ranks, 'timeout': timeout})
    try:
        ds = c.runs([spec(k, d) for k, d in zip(ks[:2], dirs[:2])], at_once=2)
        step = max(c.walls[x]/(n*2**k) for k, x in zip(ks[:2], ds))   # (s per step)
        ds += c.runs([spec(k, d, max(3600, int(3*step*n*2**k) + 600))
                      for k, d in zip(ks[2:], dirs[2:])], at_once=2)
    finally:
        c.exe = exe
    ds = ds[::-1]   # (dt/8 first, as before)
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
    differences end in round-off); top, cells 150 - 199 around the surface (reported only,
    first order there is an open problem).  Before
    the second-order reference force (b6f012f79) star was 1.2 to 1.4 on the finest pair,
    before the second-order damping (d24fc3eb5) damp 1.0.  cs: the reduced RSG deck on the
    cubed sphere, its seed (1 %) over the whole star (band = old: n2 seeds cells 134 -
    161 alone, the rest at rest), a fixed ray set, 20 steps; vrms: the zones' v_r.  Its
    merged groups (8, 4, 2 cells wide up to x1 cells 1, 11, 26) are one cell of the
    radiation solve (merge_lat_one): with the older merging v_r was 0.1 to 0.6 there.
    Zones wall, cells 0 - 2, and merge, 12 - 14, just above the change from 4 to 2: E is
    still first order in part (its shell mean, errors 1e-9 and 2e-8), "open" bounds."""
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
                  'hydro/merge_lat_one': 'true', 'rad_vet/vet_gd_rotate_dt': 0})
    st = dict(TIGHT, **STOP)
    if g == 'cs':   # (at the wall v_r is 100 cm/s: 1e-12 is 1/2 of the finest difference)
        st.update({'rad_vet/newton_dv_tol': 1e-14, 'rad_vet/newton_conv_max': 1e-14,
                   'rad_vet/solver_tol': 1e-15})
    s = star_run(c, 'start', dict(o, **st), g=g)
    out = {'layer': 'star_damp: layer' in open(os.path.join(s, 'run.log')).read()}
    z = (('damp', slice(4, 8)), ('star', slice(16, 48)), ('top', slice(150, 200)))
    if g == 'cs':
        z += (('wall', slice(0, 3)), ('merge', slice(12, 15)))
    return dt_ladder(c, s, '*.hydro.hst', z, out, ranks=1 if g == 'sp' else 6, star=True,
                     rst_out='output9' if g == 'sp' else 'output5')


def t_restart_packed(c):
    """packed restart files (<output>/compress): the rotating shell on 4 MeshBlocks, 2
    ranks, 6 cycles straight against 3 + a restart from a packed file on 4 ranks and on 1
    rank; the packed file holds less than the plain one (ratio) and gives the same."""
    o = {'mesh/nx2': 16, 'mesh/nx3': 16, 'mesh/ix2_bc': 'periodic', 'mesh/ox2_bc':
         'periodic', 'meshblock/nx2': 8, 'meshblock/nx3': 8, 'time/nlim': 6}
    a = c.run('shell_sp.athinput', 'straight', o, ranks=2)
    size, out = {}, {'warnings': warn(a)}
    for tag, pk in (('plain', 'false'), ('packed', 'true')):
        d = c.run('shell_sp.athinput', tag, dict(o, **{
            'time/nlim': 3, 'output9/file_type': 'rst', 'output9/dcycle': 3,
            'output9/compress': pk}), ranks=2)
        rst = os.path.abspath(vett.glob_rst(d)[-1])
        size[tag] = os.path.getsize(rst)
        for n in (4, 1):
            r = c.run('', '%s_np%d' % (tag, n), {
                'time/nlim': 6, 'output9/dcycle': 1000}, restart=rst, ranks=n)
            out['maxdiff_%s_np%d' % (tag, n)] = vett.compare_dirs(
                a, r, last_only=True)[1]
            out['warnings'] += warn(r)
    out['ratio'] = size['packed']/size['plain']
    return out


def t_x1_blocks_star(c):
    """star_small (star_vet, the drive's ledger and live gravity on) with 2 MeshBlocks
    along x1 against 1, <mesh>/layout_tile_x1 64, 4 cycles: dumps and histories bitwise
    (maxdiff_x1), the drive's log byte for byte (drive_log_equal); 2 along x1 on 2 ranks
    (maxdiff_ranks);
    2 along x1 straight vs 2 cycles + a restart to 4 (maxdiff_restart); no CLEAN
    WARNING."""
    o = {'time/nlim': 4, 'meshblock/nx2': 4, 'meshblock/nx3': 4, 'mesh/layout_tile': 4,
         'mesh/layout_tile_x1': 64, 'output2/dcycle': 2, 'output3/dcycle': 2,
         'problem/star_drive_ledger': 'true', 'problem/star_gm_live': 'true'}
    a = star_run(c, 'x1', dict(o, **{'meshblock/nx1': 256}))
    b = star_run(c, 'x2', dict(o, **{'meshblock/nx1': 128}))
    b2 = star_run(c, 'x2_np2', dict(o, **{'meshblock/nx1': 128}), ranks=2)
    r = star_run(c, 'x2_rst', dict(o, **{'meshblock/nx1': 128, 'time/nlim': 2,
                                         'output9/file_type': 'rst',
                                         'output9/dcycle': 2}))
    rst = sorted(vett.glob_rst(r))[-1]
    for f in vett.bins(r) + vett.hsts(r):
        os.remove(f)
    star_run(c, 'x2_rst', {'time/nlim': 4}, restart=os.path.relpath(rst, r))
    for f in vett.glob_rst(r):
        os.remove(f)
    logs = [open(os.path.join(d, 'bsg3d.stardrive.txt')).read() for d in (a, b, b2)]
    return dict(maxdiff_x1=vett.compare_dirs(a, b)[1],
                maxdiff_ranks=vett.compare_dirs(b, b2)[1],
                maxdiff_restart=vett.compare_dirs(b, r, last_only=True)[1],
                drive_log_equal=int(logs[0] == logs[1] == logs[2]),
                warnings=warn(a, b, b2, r))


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


def t_star_smoke(c):
    """the star_small deck (decks/star_small.athinput, 256 x 8 x 8; the decided production
    scheme keys and tables) for 20 cycles against the stored history: dev = largest
    |x - x_ref| / max|x_ref| over the columns STAR_COLS and all rows.  The stored history
    is a CFL-step answer, whose time error is larger than the bound.  It guards the stars'
    recipe (advect_face = hydro, the faces by optical depth, the code defaults); its start
    is cell noise, so it cannot tell which form is right (star_wave can).  Judged from
    cycle 9 on (history row = cycle), for every kind of rays (USER 12-22, from 3 before;
    the limit unchanged): cycles 3-8 measure the start-up (the light of the noise start
    settling, where the ray scheme alone moves L_top by a share that flips sign with the
    resolution), not the scheme; today's rays' own L_top error is below the limit from
    about cycle 9.  The earlier cycles are printed by cycle, not judged.  Stored on the
    lean ray with the fresh star defaults (12-19), so the bound guards against change, not
    accuracy."""
    d = star_run(c, 'run', {'rad_vet/advect_face': 'hydro'})
    out = {'warnings': warn(d)}
    out['dev'], out['worst'] = star_dev(d, None, row0=9)
    for n in range(3, 9):
        print('cycle %d (start-up, not judged): dev %.3g worst %s' % (
            (n,) + star_dev(d, None, row0=n, rows=1)))
    return out


def t_star_walk(c):
    """star_smoke's run against the history of the exact walk (ray_fvc, build trk_c, ref/
    star_walk.*.hst) from history row 3 on: per column largest |x - x_walk| / max|x_walk|.
    The walk's light is noisy (L_top 4.0e37 to 1.3e38 in rows 6-7): A fails L_top and
    L_intE here too, so these two do not rank a method."""
    d = star_run(c, 'run', {'rad_vet/advect_face': 'hydro'})
    out = {'warnings': warn(d)}
    for h, cols in (('user', ('Etot', 'e_gas', 'E_rad', 'L_bot', 'L_midE', 'L_intE',
                              'L_top')), ('hydro', ('mass', '1-KE', '2-KE', '3-KE'))):
        la, a = vett.read_hst(os.path.join(d, 'bsg3d.%s.hst' % h))
        lb, b = vett.read_hst(os.path.join(HERE, 'ref', 'star_walk.%s.hst' % h))
        for n in cols:
            x, y = a[3:, la.index(n)], b[3:, lb.index(n)]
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
    whose tracks were 51 % wrong here passed star_smoke and star_stop, 12-22.)"""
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
    with dt/4 (ref/star_wave.txt), over the rms of these."""
    d = star_run(c, 'run', {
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
    nowhere (drho); rms: the largest shell rms of de/e.  4 ranks vs 1 (maxdiff_ranks)."""
    o = {'problem/star_ic_profile_amp': 0.0, 'problem/star_seed_band': 'n2',
         'time/nlim': 1,
         'meshblock/nx2': 4, 'meshblock/nx3': 4, 'mesh/layout_tile': 4,
         'output2/dcycle': 1, 'output2/bin_double': 'true'}
    d = [star_run(c, 'off', dict(o, **{'problem/star_seed': 0.0}))]
    for n in (1, 4):
        d.append(star_run(c, 'np%d' % n, dict(o, **{'problem/star_seed': 1e-3}), ranks=n))
    w = [vett.read_bin(vett.bins(q, 'hydro_w')[0]) for q in d[:2]]
    de = w[1]['eint']/w[0]['eint'] - 1.0
    r, on = w[0]['_x1v'], np.abs(de).max((0, 1)) > 0.0
    lo, hi = r[on].min(), r[on].max()
    return dict(rlo=float(lo), rhi=float(hi),
                gaps=int((~on[(r >= lo) & (r <= hi)]).sum()),
                rms=float(np.sqrt((de**2).mean((0, 1))).max()),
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
    rotating set, general EOS, well-balanced x1, fofc; 274 x 16 x 16 cells a panel),
    without its start-up relaxation: 2 cycles on 6 ranks and a restart to 3 on 6 and 3
    ranks: bitwise (maxdiff_r3).  The solver's and the hydro's scratch lies over the rays'
    intensities there (mem_arena), in another place for another number of blocks per rank:
    an entry read before its stage has written it shows up as a difference."""
    deck = os.path.abspath(os.path.join(HERE, '..', '..', 'inputs', 'stars',
                                        'star3d_cs_small.athinput'))
    o = {'time/nlim': 2, 'output2/dcycle': 3, 'output3/dcycle': 3, 'output5/dcycle': 2}
    exe, c.exe = c.exe, c.star
    try:
        for tag in ('leg', 'r6', 'r3'):
            os.makedirs(os.path.join(c.dir, tag), exist_ok=True)
            os.symlink(STAR_DATA, os.path.join(c.dir, tag, 'star3d_data'))
        # (HIP: more than 2 ranks per GPU stop without it)
        hw = {'GPU_MAX_HW_QUEUES': '2'}
        d = c.run(deck, 'leg', o, ranks=6, env_add=hw)
        rst = os.path.abspath(sorted(vett.glob_rst(d))[-1])
        r = {n: c.run('', 'r%d' % n, {'time/nlim': 3}, restart=rst, ranks=n,
                      env_add=hw)
             for n in (6, 3)}
        for x in (d, *r.values()):   # (large)
            for p in vett.glob_rst(x):
                os.remove(p)
    finally:
        c.exe = exe
    log = [open(os.path.join(x, 'run.log')).read() for x in (d, r[6], r[3])]
    return dict(maxdiff_r3=vett.compare_dirs(r[6], r[3], last_only=True)[1],
                warnings=sum(vett.warnings(x) for x in log),
                arena=min(x.count('of solver and hydro scratch over') for x in log))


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
        gt = 2.62502e27/v[0]['_x1v']**2*v[0]['time']
        out['d_' + tag] = float((np.abs(v[1]['velx'] - v[0]['velx'])/gt).max())
    return out


def t_wb_star(c):
    """the stars' well-balance mode (wellbalance_dynamic, wb_x1, force_reference =
    wb_level, fixed GL 7 x 18 rays) on the unseeded BSG column, 20 cycles; largest
    velocities / c_s. prof: the production start (the MESA profile as supplied, point
    mass); in_vr, r < 2.4e12: the profile's own residual (0.6 - 0.9 % g: M(r) is 1 % above
    star_gm, mu), so it is bounded from below; in_lat, r < 3.2e12 (merged and free cells):
    a symmetric star has no lateral velocity; rigid: merge_lat_mom = rigid, whose spurious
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
    for tag, o in (('prof', {}), ('rigid', {'hydro/merge_lat_mom': 'rigid'}), ('eq', eq)):
        d = star_run(c, tag, dict(o, **{'problem/star_ic_profile_amp': 0.0}))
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
    S += [('rhse_cart.athinput', 'wb_' + g, o, {}) for g, o in wbs]
    # <mhd>: the envelope (dynamic WB) without and with an oblique field; div B
    mdyn = dict({k.replace('hydro/', 'mhd/'): v for k, v in CSTR_DYN.items()}, **{
        'mesh/use_grid_stretch_r': 'true', 'mesh/f_stretch_r': 2.0,
        'output2/file_type': 'bin',
        'output2/variable': 'mhd_divb', 'output2/dt': 0.5, 'output2/bin_double': 'true'})
    fld = {'problem/rh_b%d' % q: 0.02 for q in (1, 2, 3)}
    mwbs = [(g + f, dict(mdyn, **gs, **fo)) for g, gs in (('u', uni), ('s', {}))
            for f, fo in (('', {}), ('_field', fld))]
    S += [('mhd_rhse_ct.athinput', 'mwb_' + g, o, {}) for g, o in mwbs]
    # linear waves on nested stretched grids: the radiating sound wave (wave_cart) and
    # the fast magnetosonic wave (mhd_wave), L1 of E_n against the 2n run restricted
    waves = (('wave', 'wave_cart.athinput', (32, 64, 128, 256)),
             ('mwave', 'mhd_wave.athinput', (16, 32, 64, 128)))
    for tag, deck, ns in waves:
        for n in ns:
            if tag == 'mwave':
                o = mhd_wave_keys('fast', 1.0, 1.0e-6, 'x1', n)[0]
                o.update({'output1/dt': o['time/tlim'], 'output2/dt': o['time/tlim']})
            else:
                o = {'mesh/nx1': n, 'meshblock/nx1': n}
            S.append((deck, '%s%d' % (tag, n), dict(CSTR, **o), {}))
    # the ray closure on the stretched grid: the shadow of an opaque clump
    shs = (
        ('u', uni), ('s', {'mesh/use_grid_stretch_r': 'true', 'mesh/f_stretch_r': 1.0}))
    for g, gs in shs:
        S += [('rad_shadow.athinput', 'sh_' + g, gs, {}),
              ('rad_shadow.athinput', 'shn_' + g, dict(gs,
                                                       **{'problem/shadow_ratio': 1.0}),
               {})]
    # (6 cycles of 8 fixed x1 passes: a layout difference shows at once; 20 x 64 passes
    # took over an hour on a loaded node)
    lay = dict(CSTR, **{'time/nlim': 6, 'time/tlim': 1e30, 'output2/dcycle': 6,
                        'output1/dcycle': 6, 'mesh/nx2': 8, 'meshblock/nx2': 8,
                        'rad_vet/vet_x1_ptol': 0.0, 'rad_vet/vet_x1_npass': 8,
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
    ('dt_retry', t_dt_retry, True),
    ('layout_tile', t_layout_tile, True),
    ('layer_rays', t_layer_rays, False),
    ('layer_spin', t_layer_spin, False),
    ('ray_start', t_ray_start, False),
    ('trk_merge_star', t_trk_merge_star, False),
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
    ('face_surface', t_face_surface, False),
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
    ('trk_store', t_trk_store, True),
    ('trk_numbers', t_trk_numbers, True),
    ('order_time_mixed', t_order_time_mixed, False),
    ('order_time_mid', t_order_time_mid, False),
    ('order_fref', t_order_fref, True),
    ('order_time_w', t_order_time_w, False),
    ('order_thick', t_order_thick, False),
    ('order_space_mid', t_order_space_mid, False),
    ('order_thin_shell', t_order_thin_shell, False),
    ('steady_dt', t_steady_dt, True),
    ('start_given', t_start_given, True),
    ('order_steady_per', t_order_steady_per, False),
    ('order_steady', t_order_steady, False),
    ('order_time_loc', t_order_time_loc, False),
    ('order_steady_loc', t_order_steady_loc, False),
    ('rst_fail', t_rst_fail, True),
    ('rot_bath_rst', t_rot_bath_rst, False),
    ('order_stiff', t_order_stiff, False),
    ('order_space', t_order_space, False),
    ('order_mhd', t_order_mhd, False),
    ('nlte_eps1e-1', t_nlte_eps1e_1, True),
    ('nlte_eps1e-4', t_nlte_eps1e_4, False),
    ('thermal_eq', t_thermal_eq, False),
    ('mhd_equil', t_mhd_equil, True),
    ('mhd_cs_metric', t_mhd_cs_metric, True),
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
    ('rot_equil_cs', t_rot_equil_cs, True),
    ('bath_uniform', t_bath_uniform, True),
    ('open_end_sp', t_open_end_sp, True),
    ('trk_equator', t_trk_equator, True),
    ('ray_foot', t_ray_foot, True),
    ('ray_foot_geo', t_ray_foot_geo, True),
    ('ray_foot_layers', t_ray_foot_layers, True),
    ('ray_foot_cut', t_ray_foot_cut, True),
    ('ray_cut_start', t_ray_cut_start, True),
    ('ray_retry', t_ray_retry, False),
    ('ray_cut_restart', t_ray_cut_restart, True),
    ('ray_cut_limb', t_ray_cut_limb, True),
    ('trk_room', t_trk_room, False),
    ('init_flux_cs', t_init_flux_cs, True),
    ('thin_share_moving', t_thin_share_moving, True),
    ('ray_clamp', t_ray_clamp, True),
    ('momentum_box', t_momentum_box, True),
    ('p_ledger', t_p_ledger, True),
    ('conservation_lean', t_conservation_lean, True),
    ('radwave', t_radwave, False),
    ('wedge_sym', t_wedge_sym, True),
    ('large_step', t_large_step, True),
    ('floor_pay', t_floor_pay, True),
    ('floor_momentum', t_floor_momentum, True),
    ('ceiling_metric', t_ceiling_metric, True),
    ('dfl_cs_mhd', t_dfl_cs_mhd, True),
    ('inf_reject', t_inf_reject, False),
    ('cmdline_keys', t_cmdline_keys, True),
    ('key_fatal', t_key_fatal, True),
    ('restart_keys', t_restart_keys, True),
    ('ray_rst_light', t_ray_rst_light, False),
    ('star_smoke', t_star_smoke, False),
    ('star_walk', t_star_walk, False),
    ('star_stop', t_star_stop, False),
    ('star_noscat', t_star_noscat, False),
    ('star_wave', t_star_wave, False),
    ('flux_cone', t_flux_cone, False),
    ('profile_seed', t_profile_seed, False),
    ('state_reject', t_state_reject, False),
    ('star_cs_ring', t_star_cs_ring, False),
    ('wb_star', t_wb_star, False),
    ('wb_ref_cell', t_wb_ref_cell, True),
    ('order_star_column', t_order_star_column, False),
    ('kinematic_visc', t_kinematic_visc, False),
    ('order_star_column_cs', lambda c: t_order_star_column(c, 'cs'), False),
    ('mlt_time', t_mlt_time, False),
    ('idort_beams', t_idort_beams, False),
    ('idort_beams_mb', t_idort_beams_mb, False),
    ('idort_shadow', t_idort_shadow, True),
    ('idort_shadow_gl', t_idort_shadow_gl, True),
    ('idort_shadow_gd', t_idort_shadow_gd, False),
    ('idort_cylinder', t_idort_cylinder, False),
    ('idort_thermal_eq2', t_idort_thermal_eq2, False),
    ('line_uniform', t_line_uniform, False),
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
] + [('order_face_in', geotests.order_face_in, False)] + [
    ('tstop20', t_star_stop_n, False),
    ('tstols', t_star_tols, False),
    ('tstols2', functools.partial(t_star_tols, tols=(1e-7, 1e-8, 1e-9, 3e-12), nlim=20),
     False),
    ('star_patch', t_star_patch, True),
    ('tgraze5', functools.partial(geotests.graze, g='spw', ndir=60,
                                  runs=(('_e4', 1.0e4, 0.5), ('_e5', 1.0e5, 0.5))), False),
    ('ttimew0', functools.partial(geotests.time_w, g='sp', ms=(128, 256, 512), hold='w0'),
     False)] + [
    ('tclump%d' % n, functools.partial(geotests.clump, g='sp', faces=('on',), taus=(t,)),
     False) for n, t in enumerate((0.5, 1.0, 2.0, 20.0))
] + [
    ('qclump_' + g, functools.partial(geotests.clump, g=g, faces=('on',)), False)
    for g in ('cart', 'sp')] + [
    ('geo_%s_%s' % (n, g), functools.partial(f, g=g), False) for n, f in (
        ('clump', geotests.clump), ('time', geotests.time_order),
        ('shadow', geotests.shadow), ('graze', geotests.graze), ('crossing', geotests.crossing),
        ('pulse', geotests.pulse), ('thick', geotests.thick_order),
        ('time_w', geotests.time_w), ('steady', geotests.steady))
    for g in ('cart', 'sp', 'cs')] + [
    ('geo_ranks_own', geotests.ranks_own, True),
    ('geo_turn_cs', geotests.turn, False),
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
    ('flux_heat', geotests.flux_heat, False),
    ('trk_leaves', geotests.trk_leaves, True),
    ('trk_ranks_sp', functools.partial(geotests.trk_ranks, g='sp'), True),
    ('trk_ranks_cs', functools.partial(geotests.trk_ranks, g='cs'), True),
    ('trk_merge', geotests.trk_merge, True),
    ('trk_merge_cs', functools.partial(geotests.trk_merge, g='cs'), False),
    ('flux_edge', geotests.flux_edge, False),
    ('flux_edge_short', functools.partial(geotests.flux_edge, taus=(1000.0,),
                                          arms=('3', '9')), False),
    ('flux_flash', geotests.flux_flash, False),
    ('flux_breakout', geotests.flux_breakout, False),
    ('star_spots', geotests.star_spots, False),
    ('star_spots_b', functools.partial(geotests.star_spots, draw=1), False),
    ('star_spots_h', functools.partial(geotests.star_spots, draw=2), False),
    ('star_spots_hb', functools.partial(geotests.star_spots, draw=3), False),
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
    ('geo_shadow_spt', functools.partial(geotests.shadow, g='spt', n=32, steps=64), False),
    ('geo_graze_spt', functools.partial(geotests.graze, g='spt', n=32, steps=64), False),
    ('qclump_spt', functools.partial(geotests.clump, g='spt', faces=('on',), n=32,
                                     steps=64), False),
    ('geo_wall_spt', functools.partial(geotests.wall, g='spt'), False),
    ('geo_book_sp', geotests.book, False),
    ('trk_edge_sp', geotests.trk_edge, False)] + [
    ('geo_poison_' + g, functools.partial(geotests.poison, g=g), True)
    for g in ('cart', 'sp', 'cs', 'lay')] + [
    ('geo_poison_cart_edge', functools.partial(geotests.poison, g='cart',
                                               only=('band_edge',)), True)] + [
    ('fvc_wire_' + g, functools.partial(geotests.fvc_wire, g=g), False)
    for g in ('cart', 'sp', 'cs')] + [
    ('fvc_memo_dsb_cart', geotests.fvc_memo_dsb, False)] + [
    ('geo_noise_' + g, functools.partial(geotests.noise, g=g, n=n), False)
    for g, n in (('sp', 64), ('cs', 32))] + [
    ('geo_%s_%s' % (n, g), functools.partial(f, g=g), False) for n, f in (
        ('exact', geotests.exact), ('wall', geotests.wall), ('bits', geotests.bits),
        ('ranks', geotests.ranks)) for g in ('cart', 'sp', 'spf', 'cs')
    if (n, g) != ('exact', 'cart')
] + [('star_face_light', t_star_face_light, True),
     ('star_book_prod', t_star_book_prod, True)] + [
    ('star_layer_' + g, functools.partial(t_star_layer, g=g), False)
    for g in ('sp', 'cs')]


def check(name, res, ref):
    """PASS / FAIL of a test's measured values against its criteria in references.json:
    {"max": {k: bound}, "min": {k: bound}, "equal": {k: value},
     "near": {k: [reference, relative tolerance]}}; "open" (still_open) is a bound of
    "min" that is not met yet: no FAIL, but a line of its own; "min_if_reported": a bound of
    "min" on a value the test reports only in some runs (none when absent),
    "max_if_reported" the same for "max"; "equal_trk": values of "equal" with the
    shared-track rays (rad_vet/ray_trk = true); "max_float", "min_float"
    replace bounds of "max", "min" in a build that stores the rays as float (their
    round-off);
    list-valued results are checked element by element, or by their last element only
    with "last": true ("near" always takes the last element: the finest level of a
    ladder)."""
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


def still_open(res, ref):
    """a line for each bound of "open" {k: bound}: what the scheme must reach (every
    element >= bound) and does not yet; when it does, the bound belongs in "min"."""
    return ['%s %s, bound %g: %s' % (
        k, fmt(res[k]), b, 'MET, move it to "min"' if np.all(np.atleast_1d(res[k]) >= b)
        else 'not met yet') for k, b in ref.get('open', {}).items() if k in res]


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
        ref = c.ref
        if a.ray_float:
            ref = dict(ref, **{q: dict(ref.get(q, {}), **ref.get(q + '_float', {}))
                               for q in ('max', 'min')})
        if str(c.keys.get('rad_vet/ray_trk', 'false')).lower() == 'true':
            ref = dict(ref, equal=dict(ref.get('equal', {}), **ref.get('equal_trk', {})))
        bad = check(name, res, ref) if ref else ['no reference in references.json']
    except Exception as e:  # a failed run is a FAIL with its reason
        res, bad = {}, ['ERROR %s' % e]
    # (which ray solver the runs really used: a pass where no run did is no score of it)
    logs = [open(os.path.join(q, 'run.log'), errors='replace').read()
            for q, _, fs in os.walk(c.dir) if 'run.log' in fs]
    # (and the line sets they took: nc npsi nt / tangent azimuths, how often)
    sets = [m for x in logs for m in re.findall(
        r'ray_trk: set (\S+ \S+ \S+) \(tangent azimuths (\S+)\)', x)[:1]]
    if sets:
        print('LINES %-16s %s' % (name, ', '.join('%s/%s x%d' % (*q, sets.count(q))
                                                 for q in sorted(set(sets)))))
    print('WIRE %-16s %d runs, tracks %d, walk %d' % (name, len(logs), *[
        sum(1 for x in logs if re.search(w, x)) for w in (
            r'<rad_vet> ray_trk: set', r'rad_vet/ray_fvc [a-z]+:')]), flush=True)
    if not bad and not (a.keep or os.environ.get('VET_KEEP')):
        shutil.rmtree(c.dir, ignore_errors=True)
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
    a = p.parse_args()
    sel = [t for t in TESTS if (not a.quick or t[2]) and
           (not a.only or t[0] in a.only.split(','))]
    if not a.star_exe:
        for n in ('layer_spin', 'ray_start', 'trk_merge_star', 'advect_face', 'star_smoke', 'star_walk', 'star_wave', 'star_stop',
                  'x1_blocks_star',
                  'flux_cone', 'profile_seed', 'state_reject', 'star_cs_ring',
                  'wb_star', 'wb_ref_cell', 'mlt_time', 'order_star_column',
                  'order_star_column_cs', 'star_layer_sp', 'star_layer_cs'):
            if any(t[0] == n for t in sel):
                print('SKIP %-16s        needs --star-exe (a binary built with '
                      '-D PROBLEM=star_vet)' % n)
                sel = [t for t in sel if t[0] != n]
    for n in ('mpi_ranks', 'hst_ranks', 'restart_packed', 'star_cs_ring', 'star_layer_cs',
              'ray_rst_light', 'layer_limits', 'geo_ranks_cart', 'geo_ranks_sp', 'geo_ranks_spf',
              'geo_ranks_cs', 'geo_book_sp', 'trk_store'):
        if any(t[0] == n for t in sel) and not has_mpi(a):
            print('SKIP %-16s        needs an MPI build and an MPI launcher '
                  '(--mpirun)' % n)
            sel = [t for t in sel if t[0] != n]
    a.ray_float = built_with(a, r'Rays of rad_vet stored as:\s*float')
    print('clean VET test suite: %d tests, %s, %d at a time x %d threads, binary %s' % (
        len(sel), 'quick' if a.quick else 'full', a.jobs, a.threads, a.exe))
    t0, rows = time.time(), []
    with cf.ThreadPoolExecutor(a.jobs) as ex:
        futs = [ex.submit(one, a, n, f) for n, f, _ in sel]
        for f in cf.as_completed(futs):
            name, res, bad, wall = f.result()
            rows.append((name, res, bad, wall))
            print('%-4s %-16s %6.0f s  %s%s' % (
                'PASS' if not bad else 'FAIL', name, wall,
                ' '.join('%s %s' % (k, fmt(v)) for k, v in res.items()),
                ('  <- ' + '; '.join(bad)) if bad else ''), flush=True)
            for o in still_open(res, REF.get(name, {})):
                print('OPEN %-16s %s' % (name, o), flush=True)
    nf = sum(1 for r in rows if r[2])
    print('%d passed, %d failed, %.0f s' % (len(rows) - nf, nf, time.time() - t0))
    if a.record:
        json.dump({r[0]: dict(r[1], wall=r[3])
                  for r in rows}, open(a.record, 'w'), indent=1)
    sys.exit(1 if nf else 0)


if __name__ == '__main__':
    main()
