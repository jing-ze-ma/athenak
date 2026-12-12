import re,collections as C
R='/resnick/scratch/jingze/flipbis_1212/runs/'
for a in ('K0','K1','K4','K5','FS','FSC1'):
    t=C.Counter(); n=C.Counter()
    for d in (a,a+'L'):
        for l in open(R+d+'/log',errors='replace'):
            m=re.match(r'CLEAN FCONE cycle \d+ t2s \d+ (state )?cells (\d+)',l)
            if m: t['FCONE '+('state' if m[1] else 'cut')]+=int(m[2]); continue
            if l.startswith('CLEAN CLAMP'):
                for k,v in re.findall(r'(y\|E|sb|h\+-|g\+-|kmem|opac table|nan|eint|kappa_e) (\d+)',l): t['CLAMP '+k]+=int(v)
                continue
            if l.startswith('CLEAN FALLBACK'):
                for k,v in re.findall(r'(pos_gas|e_floor|ffct_left|auto_be|wb_guard) (\d+)',l): t['FALLBACK '+k]+=int(v)
                for k,v in re.findall(r'floorcap v (\d+) T (\d+)',l): t['floorcap v']+=int(k); t['floorcap T']+=int(v)
                m=re.search(r'c2p_dfloor (\d+)',l); t['c2p_dfloor']+=int(m[1]) if m else 0; continue
            for key in ('CLEAN MCAP','Zalesak','ZALESAK','face cone','FACECONE','CLEAN WBFCT','CLEAN STAGEPOS','CLEAN FLOORMOM','CLEAN STIFFWORK'):
                if key in l: n[key]+=1
            m=re.match(r'CLEAN WBFCT .* left (\d+)',l)
            if m: t['WBFCT left']+=int(m[1])
    print('== %s (cycles 1-300)'%a); print('  sums:',', '.join('%s %d'%(k,v) for k,v in sorted(t.items()))); print('  line counts:',dict(n))
