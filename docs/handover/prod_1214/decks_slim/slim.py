# slim production decks: drop keys at the code default (CLEANUP 12-14)
import re, sys, os
W = '/orion/ptmp/jinma/clean_1115/stag2/cleanup/work'
SRC = '/orion/ptmp/jinma/clean_1115/stag2/coord/notes_wt/docs/handover/prod_1214/decks'
def same(a, b):
    a = {'true': '1', 'false': '0'}.get(a, a); b = {'true': '1', 'false': '0'}.get(b, b)
    try: return float(a) == float(b)
    except ValueError: return a == b
# defaults the dump cannot see (read only when named, recipe / pgen defaults, retired keys)
KNOWN = {
 'rad_vet/verbose': '0', 'rad_vet/floorcap_report': '25', 'rad_vet/vet_gd_halo_ipc': 'false',
 'rad_vet/vet_gd_gl_nmu': '7', 'problem/star_bc_outer_r2': 'false',
 'problem/star_ic_profile': 'false', 'time/dt_retry_host': 'false',
 'hydro/split_c2p_once': 'true', 'hydro/wall_wb_onesided': 'true', 'time/dt_retry': 'true',
 'mesh/layout_invariant': 'true', 'hydro/am_transport': 'true',
 'time/evolution': 'dynamic', 'time/integrator': 'rk2', 'time/cfl_number': '0.3',
 'mesh/nghost': '3', 'hydro/rsolver': 'hllc', 'hydro/etotgrav': 'true',
 # star_wb_defaults.cpp (fresh star_vet start with <rad_vet>)
 'hydro/wellbalance_dynamic': 'true', 'hydro/wb_x1': 'true', 'hydro/wb_option': 'polytropic',
 'rad_vet/force_reference': 'wb_level', 'problem/star_nfine': '262144',
 'problem/star_bc_outer': 'outflow', 'problem/user_srcs': 'true', 'problem/user_hist': 'true',
 'rad_vet/steady_init': 'steady', 'rad_vet/implicit_bc_x1min': 'flux',
 'hydro/dfloor_keep_velocity': 'true', 'hydro/floor_from_ekin': 'true',
 'rad_vet/steady_tol': '1e-8', 'rad_vet/e_floor': '1e-4', 'problem/star_grid_dump': 'true',
 'problem/star_ic_balance': 'true', 'problem/star_ic_balance_t': 'newton',
 # star_vet.cpp kRemoved (accepted at this value only)
 'problem/star_gravity': 'wb', 'problem/star_bc_inner': 'wall',
 'problem/star_wall_closed': 'true', 'problem/star_wall_zero_flux': 'true',
 'problem/star_bc_linhao': 'false', 'problem/star_ic_rad_thin': 'false',
 'problem/star_esrc_const': '0', 'problem/star_sponge_form': 'lawson',
 'problem/star_seed_k': '4', 'problem/star_seed_kdist': 'box',
}
def retired():
    s = open('/orion/ptmp/jinma/clean_1115/stag2/cleanup/wt/src/rad_vet/params/'
             'rad_vet_params.cpp').read()
    return dict(re.findall(r'\{"((?:rad_vet|time)/[a-z0-9_]+)", "=([^"]*)"\}', s))
RET = retired()
def dump(s):
    d = {}
    for l in open('%s/dd_%s.log' % (W, s), errors='replace'):
        h, df, o, a = l.rstrip('\n').rsplit('|', 3); _, b, k, v = h.split('|', 3)
        d[b + '/' + k] = (v, df, int(o), int(a))
    return d
def deckvals():
    V = {}
    for st in ('t9l62', 'bsg', 'm35mms', 'm35zams'):
        blk = None
        for line in open('%s/%s.athinput' % (SRC, st)):
            s = line.split('#')[0].strip(); m = re.match(r'<(.+)>', s)
            if m: blk = 'rad_vet' if m.group(1) == 'rad_m1' else m.group(1); continue
            if '=' in s:
                k, v = [x.strip() for x in s.split('=', 1)]
                V.setdefault(blk + '/' + k, []).append(v)
    return {k: all(same(v[0], x) for x in v) for k, v in V.items()}
UNIFORM = deckvals()
def slim(star, piece, out):
    D = dump(piece); blk = None; kept = []; drop = []
    for line in open('%s/%s.athinput' % (SRC, star)):
        s = line.split('#')[0].strip()
        m = re.match(r'<(.+)>', s)
        if m:
            blk = m.group(1); kept.append(line); continue
        if '=' not in s or blk in ('comment', 'job') or blk.startswith('output'):
            kept.append(line); continue
        k, v = [x.strip() for x in s.split('=', 1)]
        key = ('rad_vet' if blk == 'rad_m1' else blk) + '/' + k
        why = None
        t = D.get(key)
        if key in RET and same(v, RET[key]): why = 'retired, accepted at ' + RET[key]
        elif t and t[2] == 1 and not t[3]: why = 'never read'
        elif not UNIFORM[key]: why = None
        elif key in KNOWN and same(v, KNOWN[key]): why = 'default ' + KNOWN[key]
        elif key in RET and same(v, RET[key]): why = 'retired, accepted at ' + RET[key]
        elif t and t[2] == 1 and t[1] != '' and same(v, t[1]): why = 'default ' + t[1]
        elif t and t[2] == 1 and not t[3]: why = 'never read'
        if why: drop.append('%s = %s  (%s)' % (key, v, why))
        else: kept.append(line)
    # empty blocks: drop the header too
    res = []; i = 0
    while i < len(kept):
        l = kept[i]
        if re.match(r'\s*<.+>', l):
            j = i + 1
            while j < len(kept) and not re.match(r'\s*<.+>', kept[j]): j += 1
            if any('=' in x.split('#')[0] for x in kept[i+1:j]) or '<comment>' in l:
                res += kept[i:j]
            i = j; continue
        res.append(l); i += 1
    hdr = ('# SLIM deck (CLEANUP 12-14): decks/%s.athinput with every key at the code default\n'
           '# of the cleanup branch removed (list: %s.dropped.txt); bitwise to the full deck.\n'
           % (star, star))
    open(out, 'w').write(hdr + ''.join(res))
    return drop
if __name__ == '__main__':
    od = sys.argv[1]; os.makedirs(od, exist_ok=True)
    for st, pc in (('t9l62', 't9s'), ('bsg', 'bsgs'), ('m35mms', 'm35mmss'),
                   ('m35zams', 'm35zamss')):
        dr = slim(st, pc, '%s/%s.athinput' % (od, st))
        open('%s/%s.dropped.txt' % (od, st), 'w').write('\n'.join(dr) + '\n')
        print(st, len(dr), 'keys dropped')
