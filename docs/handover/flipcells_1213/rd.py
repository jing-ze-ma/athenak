"""rd.py: the checks every reader in this folder makes before it uses a run (AUDITF3 12-11,
SILENT-BUG CHECKLIST 7).  Each check exits with the reason instead of reading on.

  hst(dirs, name)        a history file, chained over the run directories of a restart chain:
                         one header per file (a reused directory appends a second one), the
                         same columns in every file, time strictly increasing within and
                         across files; a run that ended at tlim repeats its last row, and
                         that row is dropped with a NOTE.  -> (labels, rows)
  dumps(dirs, var, c0, cycles)   {cycle - c0: file}: every wanted cycle present; a cycle twice
                         stops unless both files hold the same arrays (the end-of-run dump
                         repeats the last cycle: the second is dropped with a NOTE).
  one_cell(d)            exits if a read_bin result comes from a layered mesh.  read_bin
                         repeats each coarse cell f times, so a cell would have an equal
                         theta / phi neighbour and neighbour tests (coolcount) would read 0.
  fresh_dir(d)           creates a run directory and exits if it already exists (mkdir, not
                         mkdir -p: histories append, and rows of a failed attempt would shift
                         every row index).
  BOX                    the named patches, one name each (k, j, i slices of the vet dumps).
"""
import glob
import os
import re
import sys

import numpy as np

# the patches of the t9l62 runs (k = phi, j = theta, i = shell); one name, one box
BOX = {
    'seam': (slice(14, 30), [(248 + q) % 256 for q in range(12)], slice(408, 430)),
    'spot2s': (slice(18, 43), slice(44, 69), slice(407, 432)),  # c140's "spot 2" (spots.py)
    'spot2e': (slice(8, 53), slice(34, 79), slice(380, 461)),   # 09i1 rule (e) (spot2e.py)
}


def box(x, name):
    k, j, i = BOX[name]
    return x[k][:, j][..., i]


def cycle(path):
    """the cycle in a dump's header"""
    return int(re.search(rb'cycle=\s*(\d+)', open(path, 'rb').read(4096))[1])


def hst(dirs, name):
    lab, rows = None, []
    for d in dirs:
        p = os.path.join(d, name)
        heads = [ln for ln in open(p) if ln.startswith('#') and '[1]=' in ln]
        if len(heads) != 1:
            sys.exit('%s: %d headers (a reused run directory?)' % (p, len(heads)))
        cols = re.findall(r'\[\d+\]=(\S+)', heads[0])
        if lab is not None and cols != lab:
            sys.exit('%s: columns differ from %s' % (p, dirs[0]))
        lab = cols
        rows += [[float(v) for v in ln.split()] for ln in open(p) if not ln.startswith('#')]
        if len(rows) > 1 and rows[-1][0] == rows[-2][0]:
            print('NOTE %s: last row repeats time %g (tlim), dropped' % (p, rows[-1][0]))
            rows.pop()
    a = np.array(rows)
    bad = np.nonzero(np.diff(a[:, 0]) <= 0)[0]
    if len(bad):
        sys.exit('%s %s: time does not increase at row %d (%g -> %g)' % (
            dirs, name, bad[0], a[bad[0], 0], a[bad[0] + 1, 0]))
    return lab, a


def dumps(dirs, var, c0=0, cycles=None):
    f = {}
    for d in dirs:
        for p in sorted(glob.glob(os.path.join(d, 'bin', '*.%s.*.bin' % var))):
            c = cycle(p) - c0
            if c in f and not same(f[c], p):
                sys.exit('%s: cycle %d twice, different data (%s, %s)' % (var, c, f[c], p))
            if c in f:   # (the end-of-run dump repeats the last cycle: the first file kept)
                print('NOTE %s: cycle %d again in %s, the same data: dropped' % (var, c, p))
                continue
            f[c] = p
    miss = [c for c in (cycles or []) if c not in f]
    if miss:
        sys.exit('%s %s: no dump at cycles %s (after c0 = %d)' % (dirs, var, miss[:20], c0))
    return f


def same(p, q):
    """two dumps of one cycle hold the same arrays (headers may differ)"""
    import vett   # (the suite's reader: VETT_DIR is on the path of every reader here)
    a, b = vett.read_bin(p), vett.read_bin(q)
    return a['_names'] == b['_names'] and all(np.array_equal(a[k], b[k]) for k in a['_names'])


def one_cell(d):
    if '_rows' in d:
        sys.exit('a layered mesh: read_bin repeats coarse cells, neighbour tests need the '
                 'rows (d["_rows"], stride f)')
    return d


def fresh_dir(d):
    os.makedirs(d)   # (FileExistsError if it exists)
    return d
