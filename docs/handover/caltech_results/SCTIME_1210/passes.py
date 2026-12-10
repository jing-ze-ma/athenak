import re,sys,numpy as np
for a in('h_2','h_t'):
    L=open(f'runs/{a}/log').read().splitlines(); P={}
    for l in L:
        m=re.match(r'CLEAN PASS cycle (\d+) t2s (\d) pass (\d+) it (\d+) de (\S+) dv (\S+) tol (\S+)',l)
        if m: P.setdefault((int(m[1])-32253,m[2]),[]).append((int(m[3]),int(m[4]),float(m[5]),float(m[6]),float(m[7])))
    for k,n in(('2','stage 1'),('3','stage 2')):
        q=[v for (c,s),v in P.items() if s==k and 64<=c<119]; N=[len(v) for v in q]; m=max(N); print(a,n,'passes per stage %.2f'%np.mean(N),'histogram',np.bincount(N).tolist()); print('    median de by pass',' '.join('%.0e'%np.median([v[i][2] for v in q if len(v)>i]) for i in range(min(m,8))),'| dv',' '.join('%.0e'%np.median([v[i][3] for v in q if len(v)>i]) for i in range(min(m,8)))); w=[('de' if v[-2][2]>v[-2][3] else 'dv') for v in q if len(v)>1]; print('    larger in the pass before the last: de',w.count('de'),'dv',w.count('dv'),'| tol',q[0][0][4])
