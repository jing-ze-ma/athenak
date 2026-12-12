#!/usr/bin/env python3
"""Scan AthenaK rad_vet logs for nonlinear-solve caps and backward-Euler fallbacks.

usage: python3 -I scan.py files.txt out.json
files.txt: one path per line (first column).  Read only on the logs.
"""
import json, os, re, sys, glob, statistics

RE_CLEAN = re.compile(r'^CLEAN cycle (\d+) t2s (-?\d+) it (-?\d+) \(sum (-?\d+)\).*?solves (\d+)')
RE_WARN = re.compile(r'^CLEAN WARNING')
RE_STAGEFAIL = re.compile(r'^CLEAN WARNING cycle (\d+) t2s (-?\d+): stage solve failed')
RE_BENC = re.compile(r'^CLEAN WARNING cycle (\d+): backward-Euler solve not converged')
RE_BEACC = re.compile(r'^CLEAN WARNING cycle (\d+) t2s (-?\d+): backward-Euler step accepted')
RE_RETRY = re.compile(r'^CLEAN RETRY cycle (\d+)')
RE_DTR = re.compile(r'^DT_RETRY (?:recovered )?cycle=(\d+)')
RE_STAGEPOS = re.compile(r'^CLEAN STAGEPOS cycle (\d+).*?: (\d+) cells')
RE_WBFCT = re.compile(r'^CLEAN WBFCT cycle (\d+).*? left (\d+)')
RE_FCONE_ST = re.compile(r'^CLEAN FCONE cycle (\d+) t2s -?\d+ state cells (\d+)')
RE_CLAMP = re.compile(r'^CLEAN CLAMP cycle (\d+).*? eint (\S+)')
RE_FB = re.compile(r'^CLEAN FALLBACK cycle (\d+): pos_gas (\S+) .*?e_floor (\S+) .*?ffct_left (\S+)')
RE_VPOS = re.compile(r'E floor raises cell-solves=(\S+)')
RE_NUM = re.compile(r'[-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?')


def warn_kind(line):
    s = line.strip()[len('CLEAN WARNING'):]
    s = re.sub(r'restart dump \S+', 'restart dump F', s)
    s = re.sub(r'restart: \S+/\S+', 'restart: KEY', s)
    s = RE_NUM.sub('N', s)
    return s[:70].strip()


def scan(path, maxit=200):
    r = dict(path=path, nclean=0, cyc_first=None, cyc_last=None, nit=[], ns=[],
             cap=[], stagefail=[], benc=[], beacc=[], retry=[], dtr=[], warn={},
             hdr=[], restart_lines=0, maxit_echo=[],
             stagepos=[0, 0], wbfct=[0, 0, 0], fcone_all=0, fcone_st=[0, 0],
             clamp=[0, 0, 0.0], fb=[0, 0.0, 0.0, 0.0, 0, 0], vpos=None)
    nitmax = None
    with open(path, 'r', errors='replace') as f:
        for i, line in enumerate(f):
            if line.startswith('CLEAN'):
                m = RE_CLEAN.match(line)
                if m:
                    c, s, it, sm, ns = (int(x) for x in m.groups())
                    r['nclean'] += 1
                    if r['cyc_first'] is None:
                        r['cyc_first'] = c
                    r['cyc_last'] = c
                    r['nit'].append(it)
                    r['ns'].append(ns)
                    if it < 0 or ns >= maxit or abs(it) >= maxit:
                        r['cap'].append((c, s, it, ns))
                    continue
                if RE_WARN.match(line):
                    k = warn_kind(line)
                    r['warn'][k] = r['warn'].get(k, 0) + 1
                    m = RE_STAGEFAIL.match(line)
                    if m:
                        r['stagefail'].append(int(m.group(1)))
                    m = RE_BENC.match(line)
                    if m:
                        r['benc'].append(int(m.group(1)))
                    m = RE_BEACC.match(line)
                    if m:
                        r['beacc'].append(int(m.group(1)))
                    continue
                m = RE_STAGEPOS.match(line)
                if m:
                    r['stagepos'][0] += 1; r['stagepos'][1] += int(m.group(2)); continue
                m = RE_WBFCT.match(line)
                if m:
                    n = int(m.group(2)); r['wbfct'][0] += 1
                    if n > 0:
                        r['wbfct'][1] += 1; r['wbfct'][2] += n
                    continue
                if line.startswith('CLEAN FCONE '):
                    r['fcone_all'] += 1
                    m = RE_FCONE_ST.match(line)
                    if m:
                        r['fcone_st'][0] += 1; r['fcone_st'][1] += int(m.group(2))
                    continue
                m = RE_CLAMP.match(line)
                if m:
                    v = float(m.group(2)); r['clamp'][0] += 1
                    if v > 0:
                        r['clamp'][1] += 1; r['clamp'][2] += v
                    continue
                m = RE_FB.match(line)
                if m:
                    a, b, c = (float(x) for x in m.groups()[1:])
                    fb = r['fb']; fb[0] += 1; fb[1] += a; fb[2] += b; fb[3] += c
                    fb[4] += a > 0; fb[5] += b > 0
                    continue
                m = RE_RETRY.match(line)
                if m:
                    r['retry'].append(int(m.group(1)))
                continue
            if line.startswith('DT_RETRY'):
                m = RE_DTR.match(line)
                if m:
                    r['dtr'].append(int(m.group(1)))
                continue
            if 'vet-positivity' in line:
                m = RE_VPOS.search(line)
                if m:
                    r['vpos'] = m.group(1)
            if 'newton_maxit' in line and len(r['maxit_echo']) < 3:
                r['maxit_echo'].append(line.strip()[:160])
            if line.startswith('<rad_vet> time_scheme=') or line.startswith('Root grid') \
               or line.startswith('Number of parallel ranks') or 'time2_auto_be' in line[:30]:
                if len(r['hdr']) < 8:
                    r['hdr'].append(line.strip()[:120])
            low = line[:60].lower()
            if 'restart' in low and ('read' in low or 'from' in low or 'restarting' in low):
                r['restart_lines'] += 1
    nit, ns = r.pop('nit'), r.pop('ns')
    if nit:
        r['nit_med'] = statistics.median([abs(x) for x in nit])
        r['nit_max'] = max(abs(x) for x in nit)
        r['nit_p99'] = sorted(abs(x) for x in nit)[int(0.99 * (len(nit) - 1))]
        r['ns_med'] = statistics.median(ns)
        r['ns_max'] = max(ns)
        r['nneg'] = sum(1 for x in nit if x < 0)
    return r


def deckinfo(d):
    """best effort from the run directory: deck keys and launch metadata"""
    out = {}
    decks = sorted(glob.glob(os.path.join(d, '*.athinput')))
    deck = None
    for p in decks:
        if p.endswith('deck.athinput') or deck is None:
            deck = p
    if deck:
        out['deck'] = os.path.basename(deck)
        blk = ''
        mesh = {}
        with open(deck, errors='replace') as f:
            for line in f:
                s = line.split('#')[0].strip()
                if s.startswith('<'):
                    blk = s
                    continue
                if '=' not in s:
                    continue
                k, v = (x.strip() for x in s.split('=', 1))
                if k == 'basename':
                    out['basename'] = v
                if blk == '<mesh>' and k in ('nx1', 'nx2', 'nx3'):
                    mesh[k] = v
                if ('amp' in k or 'seed' in k) and 'stretch' not in k:
                    out.setdefault('amp', {})[k] = v
                if k in ('newton_maxit', 'clean_maxnl'):
                    out['newton_maxit'] = v
                if k == 'time_scheme':
                    out['time_scheme'] = v
        out['mesh'] = 'x'.join(mesh.get(k, '?') for k in ('nx1', 'nx2', 'nx3'))
    meta = []
    for p in sorted(glob.glob(os.path.join(d, '*'))):
        b = os.path.basename(p)
        if not os.path.isfile(p) or os.path.getsize(p) > 2_000_000:
            continue
        if b.endswith(('.hst', '.txt', '.athinput', '.bak')) and b != 'chunks.txt':
            continue
        if 'bak' in b:
            continue
        try:
            with open(p, errors='replace') as f:
                for line in f:
                    if ('BIN=' in line or 'md5=' in line or ' -r ' in line or 'start=' in line) \
                       and len(meta) < 6:
                        meta.append(b + ': ' + line.strip()[:400])
        except Exception:
            pass
    out['meta'] = meta
    return out


def main():
    files = [l.split()[0] for l in open(sys.argv[1]) if l.strip()]
    res = []
    for p in files:
        try:
            r = scan(p)
        except Exception as e:
            r = dict(path=p, err=str(e))
        if r.get('nclean', 0) > 0 or r.get('stagefail') or r.get('dtr'):
            r['dir'] = deckinfo(os.path.dirname(p))
        res.append(r)
    json.dump(res, open(sys.argv[2], 'w'), indent=1)


if __name__ == '__main__':
    main()
