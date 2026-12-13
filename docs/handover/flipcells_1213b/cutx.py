# cutx.py VETT_DIR FLIPTXT OUT RUNDIR [NMAX]: per-cycle cubes (3 x 3 x 5 cells) round the strongest flip cells of FLIPTXT
# (flipcells.py's fc_<run>.txt: k j i first_cycle s ...), every field of every dump in RUNDIR/bin (hydro_w: dens, velx, vely,
# velz, eint; vet: vet_e, vet_f1, vet_f2, vet_f3, and any vet_vet_* closure fields), float32, one npz. Read only.
import sys, glob, re, os, numpy as np
sys.path.insert(0, sys.argv[1]); import vett
F = np.loadtxt(sys.argv[2], ndmin=2); out, rd = sys.argv[3], sys.argv[4]; nmax = int(sys.argv[5]) if len(sys.argv) > 5 else 200
F = F[np.argsort(-np.abs(F[:, 4]))]
cells, seen = [], set()
for f in F:
    c = tuple(int(v) for v in f[:3])
    if c not in seen: seen.add(c); cells.append(c)
    if len(cells) >= nmax: break
C = np.array(cells)
K, J, I = [C[:, q, None] + np.arange(-h, h + 1) for q, h in ((0, 1), (1, 1), (2, 2))]
cy = lambda p: int(re.search(rb'cycle=\s*(\d+)', open(p, 'rb').read(4096))[1])
o = {'cells': C}
for v in ('hydro_w', 'vet'):
    fs = sorted(glob.glob('%s/bin/*.%s.*.bin' % (rd, v)), key=cy)
    o[v + '_cycles'] = np.array([cy(p) for p in fs])
    R = {}
    for p in fs:
        z = vett.read_bin(p)
        for n, a in z.items():
            if isinstance(a, np.ndarray) and a.ndim == 3:
                R.setdefault(n, []).append(a[(K % a.shape[0])[:, :, None, None], (J % a.shape[1])[:, None, :, None],
                                             np.clip(I, 0, a.shape[2] - 1)[:, None, None, :]].astype(np.float32))
            elif isinstance(a, np.ndarray) and a.ndim == 1 and n.startswith('_x'): o.setdefault(n, a)
    o.update({v + '_' + n: np.array(a) for n, a in R.items()})
np.savez_compressed(out, **o)
print(out, '%.1f MB' % (os.path.getsize(out)/1e6), sorted(k for k in o if not k.endswith('cycles'))[:30])
