#!/usr/bin/env python3
"""Generate the member visitors of the dt-retry checkpoint from clang's AST.

usage: dtretry_gen.py <clang++> <flags file> <src dir>
Writes src/rad_vet/io/rad_vet_dtretry_visit.hpp, src/hydro/hydro_dtretry_visit.hpp,
src/mhd/mhd_dtretry_visit.hpp and src/diffusion/resistivity_dtretry_visit.hpp:
for every data member of RadiationVet / Hydro / MHD / Resistivity (and of the nested plain
structs listed in NESTED), one call of the visitor in declaration order --
  v.view(name, x)    any Kokkos::View (DvceArray*, HostArray*, raw Kokkos::View)
  v.dual(name, x)    any Kokkos::DualView (DualArray*)
  v.value(name, x)   everything copy-assignable that is not a View (scalars, fixed arrays,
                     enums, std::vector/std::string/std::map, plain structs)
  (nothing)          pointers, const members, threads/futures/timers/execution spaces,
                     MPI handles, task ids -- listed in a trailing comment.
Re-run by hand after adding or removing a member of these classes (docs/vet_clean/BUILD.md
section 6).  --check (a 4th argument): write nothing, list the files that differ from what
would be generated and exit 1 (fastbuild runs it after every Orion build: no silent
drift)."""
import json
import re
import subprocess
import sys
import os
if sys.version_info < (3, 8):
    raise SystemExit('dtretry_gen.py needs Python >= 3.8 (this is '
                     '%d.%d)' % sys.version_info[:2])

CLANG, FLAGS, SRC = sys.argv[1], sys.argv[2], sys.argv[3]
CHECK = sys.argv[4:] == ['--check']
STALE = []
SKIP_RE = [r'^std::thread', r'^std::future', r'Timer$', r'^MPI_', r'DevExeSpace',
           r'TaskIDs$',
           r'^std::unique_ptr',   # (owned objects made at first use: cln_hpb, cln_hpw)
           r'^ScHlPend$', r'^ScRag', r'^std::vector<MPI_Request>', r'^FofcReport$']
# members that count the exchanges of a peer-to-peer protocol (CUDA IPC halos): the peers'
# flags in device memory have moved on with the failed attempt, so these stay monotonic
# (rolled back, the next exchange would wait for -- or accept -- a stale flag)
# cln_hbuf: the storage that the unmanaged scratch views of cln_halo (not visited, not
# copyable) alias; rolled back to an older handle, the exchanges would write freed memory
# cln_halo / cln_hpb / cln_hdl: the clean ghost exchange, made at first use over cln_hbuf
# (kept) vgd_es2_made: the second execution space instance vgd_es2 (not copyable) is made
# vgd_esid / vgd_est: the early-send stamp id and its stamps (monotonic: a rolled-back id
# would match stamps the failed attempt left, and those cells would be skipped)
# pos_un_drop: the positivity report's sum over discarded attempts (CounterKeep::Restore
# adds after the checkpoint) vgd_csmb: the cubed sphere's two read-mask buffers (a cache:
# dropped after a restore, the mask kernel re-runs on reuse) cln_pcrl: the GPU PCR's lines
# of each colour (a cache keyed by the level's shape, rebuilt on a miss) cln_dbginf,
# cln_dbgrej: dbg_inf's, dbg_reject's cycle, cleared once injected (rolled back, a
# dt_retry redo would inject again, without end) cln_sgv / cln_sga0 / cln_sga1 / cln_sgd1
# / cln_sgd2 / cln_sgx / cln_sgtg: the theta-seam image geometry (SeamImage; built once
# from pcoord when the extent changes, read only) cln_wci: the CLEAN WORST scratch (E
# before the last pass, refilled by every solve) cln_xdev / cln_xdev_h: the device copies
# of kernel arguments and the bytes last copied to each slot (a cache: DevCopy rewrites a
# slot whose bytes differ; kept together, a rolled-back tag would skip a needed copy)
# vgd_tabh.mt: ScTabCompute's scratch, remade each call std::unique_ptr members (cln_hpb,
# cln_hpw): owned objects made at first use and kept, never copied vgd_tdrtop / vgd_tdrta
# / vgd_tdrcyc / vgd_tdrot / vgd_tdroa / vgd_tdrok: a restart's first-step load of cln_top,
# vgd_tda and I^{n-1}'s flags (HrTdInit), loaded
# after the checkpoints, which a redo of that step takes again (HrTdRedo): not rolled back
# dfl_th/thc/g/lay/sm: <hydro|mhd>/dfloor_flux_limit's arrays (DflInit, written before
# read in every call): made at the first step, after its checkpoint; rolled back to none,
# a retry of a fresh or restarted run's first step re-ran DflInit (a new dfl_f0 and
# exchange buffers under the old handles) wbam_u / wbam_w: wb_dirs = all + am_transport
# scratch (WbAllAmBackground, zeroed / written every call), made at the first use with the
# raw wbam_f; rolled back to none, a first step's retry or redo aborted in their deep_copy
# vgd_tdb0: vgd_tds's first stored shell, kept with vgd_tds (HrTdBase): rolled back, a
# retry of a restart's first step read the attempt's vgd_tds with the file's shell offset
# 0 (an out-of-bounds read) vgd_tdr: the restart's staged TD I^n (HrTdRst), consumed and
# freed by the first build; a checkpoint's handle would keep its 2-3 GB alive past the
# first step after a restart (scratch: a retry of that step re-reads vgd_tds, not vgd_tdr)
# vgd_tdrh: the same restart channels on the host (Time2RstSet), freed by HrTdInit; not
# checkpointed for the same reason vgd_ipc_poff/roff/pcap/grow/rneed/dcap (+ the kfr/nmpi
# reports): the CUDA IPC regions' bounds, which the peers share; kept with the regions
# (vgd_ipc_state ...): ScIpcRegrow may remake them within a step, a rolled-back bound
# would not match the peers' vray_bf: the gas's beta of the rays and the thin measure,
# remade every step (VetRayBeta, SolveBegin) from the state vgd_csmw_h / vgd_csmw_r: the
# read-mark exchange's persistent host buffers (scratch: every build writes them before it
# reads them; a copy would cost host time per checkpoint)
SKIP_NAMES = {'marena', 'cln_pcrl', 'cln_sgv', 'cln_sga0', 'cln_sga1', 'cln_sgd1', 'cln_sgd2',
              'cln_sgx',
              'cln_sgtg', 'cln_wci', 'vgd_ipc_seq', 'vgd_ipc_state', 'vgd_ipc_cs',
              'vgd_ipc_half', 'vgd_ipc_prb',
              'vgd_ipc_psig', 'vgd_ipc_phalf', 'vgd_ipc_pcs', 'vgd_ipc_pslot',
              'vgd_ipc_open',
              'vgd_ipc_poff', 'vgd_ipc_roff', 'vgd_ipc_pcap', 'vgd_ipc_grow',
              'vgd_ipc_rneed', 'vgd_ipc_dcap', 'vgd_ipc_kfr', 'vgd_ipc_nmpi',
              'cln_hbuf', 'cln_halo', 'cln_hpb', 'cln_hdl',
              'dfl_th', 'dfl_thc', 'dfl_g', 'dfl_lay', 'dfl_sm', 'wbam_u', 'wbam_w',
              'vgd_es2_made', 'vgd_esid', 'vgd_est', 'pos_un_drop', 'vgd_csmb',
              'vgd_csmw_h', 'vgd_csmw_r', 'cln_dbginf', 'cln_dbgrej', 'cln_xdev',
              'cln_xdev_h',
              'vgd_tabh.mt',   # (a nested member: its full name)
              # (the wall factor's host tables, constants of a direction set: read by the
              # ScWallUp after the ScTabCompute that fills them; copied, 100 MB a step)
              'vgd_tabh.gs', 'vgd_tabh.fc', 'vgd_tabh.fa',
              'vgd_tds', 'vgd_tdb0', 'vgd_tdm', 'vgd_tdmh', 'vgd_tdp', 'vgd_tdr',
              'vgd_tdrh',
              # (the redo state, carried into the redo; vgd_td*: changed only by an
              # accepted step)
              'cln_redo_c', 'cln_redo_n', 'vgd_tdrtop', 'vgd_tdrta', 'vgd_tdrcyc',
              'vgd_tdrot', 'vgd_tdroa', 'vgd_tdrok',
              'vray_bf'}
# structs holding Views
NESTED = ['ScTabHost', 'VetOpacTab', 'WorkVec', 'FaceVars', 'CsGeoArrays']


def ast(header, name):
    tu = '#include "athena.hpp"\n#include "mesh/mesh.hpp"\n#include "%s"\n' % header
    p = subprocess.run([CLANG] + open(FLAGS).read().split()
                       + ['-x', 'c++', '-fsyntax-only',
                       '-Xclang', '-ast-dump=json', '-Xclang', '-ast-dump-filter=' + name,
                                                               '-'],
                       input=tu, capture_output=True, text=True)
    # (a clang error, a missing include among them, leaves a partial AST: stale visitors)
    err = [ln for ln in p.stderr.splitlines() if re.search(r'\b(fatal )?error:', ln)]
    if p.returncode != 0 or err:
        raise SystemExit('dtretry_gen.py: clang failed on %s:\n%s' %
                         (header, '\n'.join(err[:20]) or p.stderr[-2000:]))
    s = p.stdout
    dec = json.JSONDecoder()
    i = 0

    def find(o):
        if isinstance(o, dict):
            if o.get('kind') in ('CXXRecordDecl',) and o.get('name') == name and \
                    o.get('completeDefinition'):
                return o
            for v in o.get('inner', []) or []:
                r = find(v)
                if r:
                    return r
        return None
    while i < len(s):
        j = s.find('{', i)
        if j < 0:
            break
        o, i = dec.raw_decode(s, j)
        r = find(o)
        if r:
            return [(f['name'], f['type']['qualType'],
                     f['type'].get('desugaredQualType', ''))
                    for f in r.get('inner', []) if f.get('kind') == 'FieldDecl']
    raise SystemExit('no complete definition of %s found (stderr: %s)'
                     % (name, p.stderr[-2000:]))


def isview(t, d):
    return (re.match(r'^(DvceArray|HostArray|ScrArray)\d', t)
            or t.startswith('Kokkos::View<')
            or 'Kokkos::View<' in d and 'DualView' not in d and not t.startswith('std::'))


def isdual(t, d): return t.startswith('DualArray') or 'DualView' in t


def emit(fields, pre, out, skipped):
    for n, t, d in fields:
        nm = pre + n
        base = re.sub(r'(\[\d+\])+$', '', t).strip()
        dims = re.findall(r'\[(\d+)\]', t[len(base):])
        if n in SKIP_NAMES or nm in SKIP_NAMES:
            why = {'cln_hbuf': ' (the storage of cln_halo, kept)',
                   'cln_halo': ' (views over cln_hbuf, kept)',
                   'cln_hpb': ' (made at first use, kept)',
                   'dfl_th': ' (DflInit, made at first use, kept)',
                   'dfl_thc': ' (DflInit, made at first use, kept)',
                   'dfl_g': ' (DflInit, made at first use, kept)',
                   'dfl_lay': ' (DflInit, made at first use, kept)',
                   'dfl_sm': ' (DflInit, made at first use, kept)',
                   'wbam_u': ' (WbAllAmBackground scratch, made with wbam_f, kept)',
                   'wbam_w': ' (WbAllAmBackground scratch, made with wbam_f, kept)',
                   'cln_hdl': ' (cell lists made at first use, kept)',
                   'vgd_es2_made': ' (vgd_es2 made, kept)',
                   'vgd_csmb': ' (read-mask cache, rebuilt on reuse)',
                   'vgd_csmw_h': ' (mark exchange scratch, written before read)',
                   'vgd_csmw_r': ' (mark exchange scratch, written before read)',
                   'vgd_esid': ' (stamp id, kept monotonic)',
                   'vgd_est': ' (stamps, kept)',
                   'cln_dbginf': ' (one-shot test injection, kept)',
                   'cln_dbgrej': ' (one-shot test injection, kept)',
                   'cln_xdev': ' (kernel-argument copies, a cache kept with cln_xdev_h)',
                   'cln_xdev_h': ' (bytes of the cln_xdev slots, kept with them)',
                   'marena': ' (scratch; DtRetry moves the Views in it)',
                   'vgd_tabh.gs': ' (a constant table, kept)',
                   'vgd_tabh.fc': ' (a constant table, kept)',
                   'vgd_tabh.fa': ' (a constant table, kept)',
                   'vgd_tabh.mt': ' (ScTabCompute scratch, remade each call)'}
            skipped.append(nm + ' : ' + t + why.get(nm,
                                                    why.get(n,
                                                            ' (protocol counter, kept '
                                                            'monotonic)')))
            continue
        if t.startswith('const ') or t.endswith('*') or '(*)' in t or t.endswith('&'):
            skipped.append(nm + ' : ' + t)
            continue
        if any(re.search(p, base) for p in SKIP_RE):
            skipped.append(nm + ' : ' + t)
            continue
        if base.startswith('DvceFaceFld'):
            for c in ('x1f', 'x2f', 'x3f'):
                out.append('  v.view("%s.%s", %s.%s);' % (nm, c, nm, c))
            continue
        if base.startswith('DvceEdgeFld'):   # MHD efld
            for c in ('x1e', 'x2e', 'x3e'):
                out.append('  v.view("%s.%s", %s.%s);' % (nm, c, nm, c))
            continue
        if base in NESTED:
            emit(SUB[base], nm + '.', out, skipped)
            continue
        if base.startswith('std::vector<') and (isview(base[12:-1], '')
                                                or base[12:-1].startswith('DvceArray')):
            out.append('  v.value("%s", %s);' % (nm, nm))
            out.append('  for (std::size_t q_ = 0; q_ < %s.size(); ++q_) {v.view("%s[]", '
                       '%s[q_]);}' % (nm, nm, nm))
            continue
        kind = 'dual' if isdual(base, d) else ('view' if isview(base, d) else 'value')
        if dims and kind != 'value':
            idx = ''.join('[q%d_]' % k for k in range(len(dims)))
            loops = ''.join('for (int q%d_ = 0; q%d_ < %s; ++q%d_) ' % (k, k, dims[k], k)
                            for k in range(len(dims)))
            out.append('  %s{v.%s("%s[]", %s%s);}' % (loops, kind, nm, nm, idx))
        else:
            out.append('  v.%s("%s", %s);' % (kind, nm, nm))


def gen(header, cls, outfile, guard, ns):
    out, skipped = [], []
    emit(ast(header, cls), '', out, skipped)
    txt = ['#ifndef %s' % guard, '#define %s' % guard, '//' + '=' * 88,
           '// AthenaK astrophysical fluid dynamics and numerical relativity code',
           '// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code'
           ' team',
           '// Licensed under the 3-clause BSD License (the "LICENSE")', '//' + '=' * 88,
           '//! \\file %s' % os.path.basename(outfile),
           '//! \\brief member visitor of the dt-retry checkpoint (driver/dt_retry.cpp),',
           '//! generated by tools/dtretry_gen.py from clang\'s AST; do not edit by hand',
           '', 'template <class V>',
           ('void %s::%s::DtRetryVisit(V &v) {' % (ns, cls) if ns else
            'void %s::DtRetryVisit(V &v) {' % cls)] + out + \
        ['}', '', '// not visited (pointers, const, threads, timers, MPI, ...):'] + \
        ['//   ' + s for s in skipped] + ['', '#endif  // %s' % guard, '']
    for q, l in enumerate(txt):   # cpplint: 90 columns (break after the name)
        if len(l) > 90 and l.startswith('  v.') and '", ' in l:
            a, b = l.split('", ', 1)
            txt[q] = a + '",\n' + ' ' * (l.index('(') + 1) + b
        elif len(l) > 90 and l.startswith('  for ('):
            a, b = l.split(' {v.', 1)
            txt[q] = a + '\n    {v.' + b
    if CHECK:
        f = os.path.join(SRC, outfile)
        if not os.path.exists(f) or open(f).read() != '\n'.join(txt):
            STALE.append(outfile)
        return
    open(os.path.join(SRC, outfile), 'w').write('\n'.join(txt))
    print('%s: %d visits, %d skipped -> %s' % (cls, len(out), len(skipped), outfile))


SUB = {n: ast('rad_vet/rad_vet.hpp', n) for n in NESTED}
gen('rad_vet/rad_vet.hpp', 'RadiationVet', 'rad_vet/io/rad_vet_dtretry_visit.hpp',
    'RAD_VET_RAD_VET_DTRETRY_VISIT_HPP_', 'radvet')
gen('hydro/hydro.hpp', 'Hydro', 'hydro/hydro_dtretry_visit.hpp',
    'HYDRO_HYDRO_DTRETRY_VISIT_HPP_', 'hydro')
gen('mhd/mhd.hpp', 'MHD', 'mhd/mhd_dtretry_visit.hpp', 'MHD_MHD_DTRETRY_VISIT_HPP_',
    'mhd')
gen('diffusion/resistivity.hpp', 'Resistivity', 'diffusion/resistivity_dtretry_visit.hpp',
    'DIFFUSION_RESISTIVITY_DTRETRY_VISIT_HPP_', '')
gen('hydro/hydro_am.hpp', 'AmModule', 'hydro/hydro_am_dtretry_visit.hpp',
    'HYDRO_HYDRO_AM_DTRETRY_VISIT_HPP_', 'hydro')
if CHECK:
    print('dtretry_gen --check: %s' % ('STALE ' + ' '.join(STALE) if STALE
                                       else 'current'))
    sys.exit(1 if STALE else 0)
