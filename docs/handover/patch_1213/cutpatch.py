#!/usr/bin/env python3
"""cutpatch.py (FLIP0, study only): a parent restart's state on a lateral sub-wedge, COPIED cell by cell (no refinement,
no blending), as a problem/star_ic_remap_file start (pgen star_vet, HSREMAP1 v1) + its deck.

usage: python3 cutpatch.py RST DECK OUTDIR --j0 J0 --nj NJ --k0 K0 --nk NK [--name NAME]
  RST   parent restart (single file, double); its MeshBlocks must span the full radius (remap_e1w.gather)
  DECK  the parent's deck; the child deck = DECK with <mesh>/<meshblock> nx2, nx3, x2min/max, x3min/max of the sub-wedge,
        lateral boundaries periodic, <time> start_time = the parent time, <problem> star_ic_remap_file.
  The sub-wedge: parent theta cells J0..J0+NJ-1, phi cells K0..K0+NK-1; its lateral ghosts are the parent's own
  neighbour cells (so the first step sees the real surroundings; the periodic boundary rewrites them after).
Read only on RST. Uses read_rst / gather / the pgen block of remap_e1w.py (beside this file)."""
import argparse, hashlib, os, re, struct, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import remap_e1w as rw

ap = argparse.ArgumentParser()
for k in ('rst', 'deck', 'outdir'): ap.add_argument(k)
for k in ('--j0', '--nj', '--k0', '--nk'): ap.add_argument(k, type=int, required=True)
ap.add_argument('--name', default='patch')
a = ap.parse_args()
os.makedirs(a.outdir, exist_ok=True)
R = rw.read_rst(a.rst)
NX1, NX2, NX3 = R['mesh']; ng = R['ng']; par = R['params']
p2a, p2b = float(par['mesh/x2min']), float(par['mesh/x2max']); p3a, p3b = float(par['mesh/x3min']), float(par['mesh/x3max'])
for s in ('x2', 'x3'):
    if par.get('mesh/use_grid_stretch_' + ('theta' if s == 'x2' else 'phi'), 'false').lower() in ('true', '1'):
        sys.exit('lateral stretching not supported')
dth, dph = (p2b - p2a)/NX2, (p3b - p3a)/NX3
hyd = rw.gather(R, 'hyd', R['nh'])[:5]; m1 = rw.gather(R, 'vet', 4); f01 = rw.gather(R, 'f0x1', 1, face1=True)[0]
J = (np.arange(a.j0 - ng, a.j0 + a.nj + ng)) % NX2; K = (np.arange(a.k0 - ng, a.k0 + a.nk + ng)) % NX3
cut = lambda x: x[..., K, :, :][..., :, J, :] if x.ndim == 4 else x[K][:, J]
pg = R['blocks'].get(b'PGENST01', b'')
t = R['time']; x2a, x2b = p2a + a.j0*dth, p2a + (a.j0 + a.nj)*dth; x3a, x3b = p3a + a.k0*dph, p3a + (a.k0 + a.nk)*dph
fn = os.path.join(a.outdir, a.name + '.remap')
with open(fn, 'wb') as f:
    f.write(b'HSREMAP1' + struct.pack('<8i', 1, ng, NX1, a.nj, a.nk, 5, 4, 0) +
            struct.pack('<7d', t, float(par['mesh/x1min']), float(par['mesh/x1max']), x2a, x2b, x3a, x3b))
    f.write(struct.pack('<Q', len(pg))); f.write(pg)
    for q in (hyd, m1): f.write(np.ascontiguousarray(cut(q), dtype='<f8').tobytes())
    f.write(np.ascontiguousarray(cut(f01), dtype='<f8').tobytes())
md5 = hashlib.md5(open(fn, 'rb').read()).hexdigest()
d = open(a.deck).read()
def setkey(txt, blk, key, val):
    L = txt.split('\n'); bi = None
    for n, l in enumerate(L):
        if re.match(r'\s*<\s*%s\s*>' % re.escape(blk), l): bi = n; continue
        if bi is not None and re.match(r'\s*<', l): break
        if bi is not None and re.match(r'\s*%s\s*=' % re.escape(key), l): L[n] = '%-24s = %s   # cutpatch' % (key, val); return '\n'.join(L)
    if bi is None: sys.exit('block <%s> not in deck' % blk)
    L.insert(bi + 1, '%-24s = %s   # cutpatch' % (key, val)); return '\n'.join(L)
for blk in ('mesh', 'meshblock'):
    d = setkey(d, blk, 'nx2', str(a.nj)); d = setkey(d, blk, 'nx3', str(a.nk))
for k, v in (('x2min', x2a), ('x2max', x2b), ('x3min', x3a), ('x3max', x3b)): d = setkey(d, 'mesh', k, repr(v))
for k in ('ix2_bc', 'ox2_bc', 'ix3_bc', 'ox3_bc'): d = setkey(d, 'mesh', k, 'periodic')
d = setkey(d, 'time', 'start_time', repr(t)); d = setkey(d, 'problem', 'star_ic_remap_file', os.path.abspath(fn))
open(os.path.join(a.outdir, a.name + '.athinput'), 'w').write(d)
print('parent t %.17g cycle %s mesh %s ng %d; patch theta cells %d..%d phi %d..%d; %s %d bytes md5 %s; pgen block %d bytes' % (
    t, R['ncycle'], R['mesh'], ng, a.j0, a.j0 + a.nj - 1, a.k0, a.k0 + a.nk - 1, fn, os.path.getsize(fn), md5, len(pg)))
