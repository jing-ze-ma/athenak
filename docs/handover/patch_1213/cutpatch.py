#!/usr/bin/env python3
"""cutpatch.py (FLIP0, study only): a parent restart's state on a lateral sub-wedge, COPIED cell by cell (no refinement,
no blending), as a problem/star_ic_remap_file start (pgen star_vet, HSREMAP1 v1) + its deck.

usage: python3 cutpatch.py RST DECK OUTDIR --j0 J0 --nj NJ --k0 K0 --nk NK [--name NAME]
  RST   parent restart (single file, double); its MeshBlocks must span the full radius (remap_e1w.gather)
  DECK  the parent's deck; the child deck = DECK with <mesh>/<meshblock> nx2, nx3, x2min/max, x3min/max of the sub-wedge,
        theta boundaries reflecting (mirror rays), phi periodic, <time> start_time = the parent time, <problem> star_ic_remap_file.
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


def read_rst2(fn):
    """read_rst for today's restart writer (fe7ac067b on): any 8-byte upper-case/digit magic block before the
    per-MeshBlock record is skipped; only the record's head is decoded (hydro u0 [nhydro], rad_vet u0 [4], f0x1),
    which is all cutpatch needs. nhydro = 5 + hydro/nscalars. Checks: the record holds at least these slabs and
    the file size is data_off + nmb x data_size."""
    fsz = os.path.getsize(fn)
    with open(fn, 'rb') as f:
        head = f.read(min(fsz, 4 << 20))
    pe = head.find(b'<par_end>')
    if pe < 0:
        sys.exit('no <par_end> in ' + fn)
    pos = head.find(b'\n', pe) + 1
    ptxt = head[:pos].decode('latin-1')
    par = rw.parse_params(ptxt)
    with open(fn, 'rb') as f:
        f.seek(pos)
        h = f.read(252)
        nmb, root_level = struct.unpack_from('<ii', h, 0)
        mi = struct.unpack_from('<19i', h, 80)
        bi = struct.unpack_from('<19i', h, 156)
        t, dt = struct.unpack_from('<dd', h, 232)
        ncyc, = struct.unpack_from('<i', h, 248)
        lloc = np.frombuffer(f.read(nmb * 20), dtype='<i4').reshape(nmb, 5)
        f.read(nmb * 4)
        blocks, order = {}, []
        while True:
            mg = f.read(8)
            if len(mg) == 8 and all(65 <= c <= 90 or 48 <= c <= 57 for c in mg):
                nb, = struct.unpack('<Q', f.read(8))
                blocks[mg] = f.read(nb)
                order.append(mg.decode())
                continue
            data_size, = struct.unpack('<Q', mg)
            data_off = f.tell()
            break
    if data_off + nmb * data_size != fsz:
        sys.exit('restart size mismatch: off %d + %d x %d != %d (blocks %s)' % (data_off, nmb, data_size, fsz, order))
    ng = mi[0]
    n1, n2, n3 = bi[1] + 2 * ng, bi[2] + 2 * ng, bi[3] + 2 * ng
    nc = n1 * n2 * n3
    nh = 5 + int(par.get('hydro/nscalars', '0'))
    need = nc * (nh + 4) + n3 * n2 * (n1 + 1)
    if need * 8 > data_size:
        sys.exit('per-MeshBlock record (%d B) smaller than hydro u0 + vet u0 + f0x1 (%d B)' % (data_size, need * 8))
    off = {'hyd': 0, 'vet': nh * nc, 'f0x1': (nh + 4) * nc}
    return dict(fn=fn, params=par, ptxt=ptxt, time=t, dt=dt, ncycle=ncyc, nmb=nmb, lloc=lloc, blocks=blocks,
                order=order, data_off=data_off, data_size=data_size, ng=ng, mesh=mi[1:4], mb=bi[1:4],
                n=(n1, n2, n3), nh=nh, off=off)
a = ap.parse_args()
os.makedirs(a.outdir, exist_ok=True)
R = read_rst2(a.rst)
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
print('blocks %s nh %d; cut rho %.3e..%.3e, E %.3e..%.3e (must be > 0)' % (R['order'], R['nh'], cut(hyd)[0].min(), cut(hyd)[0].max(), cut(m1)[0].min(), cut(m1)[0].max()))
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
for k in ('ix2_bc', 'ox2_bc'): d = setkey(d, 'mesh', k, 'reflect')   # (theta: a periodic wedge must be centred on the equator)
for k in ('ix3_bc', 'ox3_bc'): d = setkey(d, 'mesh', k, 'periodic')
# (the parent's radial mesh as the restart has it: a deck whose values were overridden on the command line)
for k in ('nx1', 'x1min', 'x1max', 'nghost'):
    if 'mesh/' + k in par: d = setkey(d, 'mesh', k, par['mesh/' + k])
d = setkey(d, 'meshblock', 'nx1', par.get('meshblock/nx1', par['mesh/nx1']))
lt = int(par.get('mesh/layout_tile', '0') or 0)
if lt > min(a.nj, a.nk): d = setkey(d, 'mesh', 'layout_tile', str(min(a.nj, a.nk)))
d = setkey(d, 'time', 'start_time', repr(t)); d = setkey(d, 'problem', 'star_ic_remap_file', os.path.abspath(fn))
open(os.path.join(a.outdir, a.name + '.athinput'), 'w').write(d)
print('parent t %.17g cycle %s mesh %s ng %d; patch theta cells %d..%d phi %d..%d; %s %d bytes md5 %s; pgen block %d bytes' % (
    t, R['ncycle'], R['mesh'], ng, a.j0, a.j0 + a.nj - 1, a.k0, a.k0 + a.nk - 1, fn, os.path.getsize(fn), md5, len(pg)))
