# hdrdiff.py FILE.rst DECK: keys whose value in the restart file's header differs from the deck's, and keys only one of them has (old names read as new)
import re, sys
B = {'true': '1', 'false': '0', 'hesdirk2': 'sdirk2', 'copy': 'outflow'}
R = {'conv_max': 'newton_conv_max', 'conv_kappa': 'newton_conv_kappa', 'conv': 'newton_conv', 'maxit': 'solver_maxit', 'maxnl': 'newton_maxit', 'tol': 'solver_tol', 'tol_nl': 'newton_tol',
     'init': 'steady_init', 'init_n': 'steady_n', 'init_tol': 'steady_tol', 'init_dtfac': 'steady_dtfac', 'ray_cut_r': 'ray_cut_r', 'rot_fuse': 'ring_fuse', 'stag_mg_levels': 'solver_mg_levels', 'stag_xdonor_freeze': 'face_xdonor_freeze'}
def read(p):
    d, b, raw = {}, '', b''
    with open(p, 'rb') as f:
        while b'<par_end>' not in raw and len(raw) < 1 << 22:
            q = f.read(1 << 16); raw += q
            if not q: break
    for l in raw.split(b'<par_end>')[0].decode('latin1').splitlines():
        s = l.split('#')[0].strip(); m = re.match(r'<(\w+)>', s)
        if m: b = m[1].replace('rad_m1', 'rad_vet'); continue
        if '=' not in s or b in ('', 'comment') or b.startswith('output'): continue
        k, v = (x.strip() for x in s.split('=', 1))
        if b == 'problem': k = re.sub('^h[es]_', 'star_', k).replace('star_ic_linhao', 'star_ic_profile')
        if b == 'rad_vet' and k[:6] == 'clean_': k = R.get(k[6:], k)
        d[b + '/' + k] = v
    return d
def same(x, y):
    x, y = B.get(x, x), B.get(y, y)
    try: return float(x) == float(y)
    except ValueError: return x == y
a, c = read(sys.argv[1]), read(sys.argv[2])
print('DIFFERENT (file | deck)'); [print(' ', k, '|', a[k], '|', c[k]) for k in sorted(a.keys() & c.keys()) if not same(a[k], c[k])]
print('ONLY IN THE FILE'); [print(' ', k, '=', a[k]) for k in sorted(a.keys() - c.keys())]
print('ONLY IN THE DECK'); [print(' ', k, '=', c[k]) for k in sorted(c.keys() - a.keys())]
