import re,collections as C
R='/resnick/scratch/jingze/flipbis_1212/runs/'
c0=32253
for a in ('FS','FSnc'):
    rows=C.OrderedDict()
    for d in (a,a+'L'):
        for l in open(R+d+'/log',errors='replace'):
            m=re.match(r'CLEAN cycle (\d+) t2s (\d+) it (-?\d+) \(sum (\d+)\).* solves (\d+) caps (\d+)',l)
            if m:
                c=int(m[1])-c0; r=rows.setdefault(c,{}); r['s%s'%m[2]]=(int(m[5]),int(m[4]),int(m[6]),int(m[3])); continue
            m=re.match(r'CLEAN FCONE cycle (\d+) t2s (\d+) (state )?cells (\d+)',l)
            if m:
                c=int(m[1])-c0; r=rows.setdefault(c,{}); k=('st' if m[3] else 'cut')+m[2]; r[k]=r.get(k,0)+int(m[4])
            if 'CONESTALL' in l or 'solver_maxit' in l:
                m=re.search(r'cycle (\d+)',l); c=int(m[1])-c0 if m else -1; r=rows.setdefault(c,{}); r['flag']=r.get('flag',0)+1
    with open('p89_%s.txt'%a,'w') as f:
        f.write('cycle  t2s2:solves,Krylov,caps,it  t2s3:solves,Krylov,caps,it  FCONE cut2/cut3 state2/state3  CONESTALL+maxit\n')
        for c,r in rows.items():
            if 0<=c<=140: f.write('%4d  %s  %s  %s/%s %s/%s  %d\n'%(c,r.get('s2'),r.get('s3'),r.get('cut2',0),r.get('cut3',0),r.get('st2',0),r.get('st3',0),r.get('flag',0)))
    caps=sum(v[2] for r in rows.values() for k,v in r.items() if k in ('s2','s3'))
    big=[c for c,r in rows.items() if 0<=c<=140 and any(k in ('s2','s3') and v[1]>400 for k,v in r.items())]
    print(a,'cycles',len([c for c in rows if 0<=c<=140]),'caps sum',caps,'CONESTALL/maxit lines',sum(r.get('flag',0) for r in rows.values()),'stages with Krylov>400 at cycles',big[:30])
