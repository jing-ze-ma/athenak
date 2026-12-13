import re,glob,statistics as S,filecmp,os
def times(n):
    t={}
    for l in open('log_%s'%n,errors='replace'):
        m=re.match(r'elapsed=(\S+) cycle=(\d+)',l)
        if m: t[int(m[2])]=float(m[1])
    return t
for p in ('t9','bsg'):
    print('==',p)
    for a in ('T0a','L2','L1','L1h','T0b'):
        n='%s_%s'%(p,a); t=times(n); d=[t[c]-t[c-1] for c in range(10,40) if c in t and c-1 in t]
        rows=[l.split(', ') for l in open('smi_%s.txt'%n) if l.count(',')==2]; g={}
        for ts,i,m in rows: g.setdefault(i,[]).append(int(m))
        peak=[max(g[i]) for i in sorted(g)]; half=[S.median(v[len(v)//2:]) for i,v in sorted(g.items())]
        L=open('log_%s'%n,errors='replace').read()
        cw=len([l for l in L.splitlines() if 'CLEAN WARNING' in l and 'restart' not in l]); dr=L.count('DT_RETRY cycle')
        hst='n/a' if a=='T0a' else ' '.join('%s %s'%(h, 'BITWISE' if filecmp.cmp(glob.glob('run_%s_T0a/*.%s.hst'%(p,h))[0],glob.glob('run_%s/*.%s.hst'%(n,h))[0],shallow=False) else 'DIFF') for h in ('user','hydro'))
        print('%-4s median s/cycle 10-39 %.4f | peak MiB %s | steady (median 2nd half) %s | CW %d DT_RETRY %d | hst vs T0a: %s'%(a,S.median(d),peak,[int(x) for x in half],cw,dr,hst))
    for a in ('T0a','L1','L1h'):
        L=[l.strip() for l in open('log_%s_%s'%(p,a),errors='replace') if 'mem_arena' in l or 'hrflux_rays_td_inplace' in l]
        print('  %s mem_arena/hrflux lines (%d):'%(a,len(L))); [print('    '+x[:200]) for x in L[:6]]
