import re,numpy as np
S='/resnick/scratch/jingze/'; rd=lambda p:{round((float(l.split()[0])-2.970084e6)/95.14):[float(v) for v in l.split()] for l in open(p) if l[0]!='#'}
for a,D in(('fsd1',['runs/fsd1']),('fsd2',[S+'facesurf_1210/runs/fsd2','runs/fsd2L']),('sw2',[S+'sweeps_1210/runs/sw2','runs/sw2L']),('1 sweep today v_t',[S+'sch_1210/runs/v_t'])):
    d={}; I={2:{},3:{}}; 
    for p in D:
        L=open(p+'/log').read(); t={int(c)-32253:float(e) for e,c in re.findall(r'^elapsed=(\S+) cycle=(\d+)',L,re.M)}; k=sorted(t); d.update({b:t[b]-t[a_] for a_,b in zip(k[2:-2],k[3:-1])})
        for c,s,x,n in re.findall(r'^CLEAN cycle (\d+) t2s (\d) it \d+ \(sum (\d+)\).*solves (\d+)',L,re.M): I[int(s)][int(c)-32253]=(int(x),int(n))
    o=[]
    for w in((5,23),(41,63),(64,91),(92,119)):
        v=[d[c] for c in range(w[0],w[1]+1) if c in d]
        if v: g=lambda s,j:np.mean([I[s][c][j] for c in range(w[0],w[1]+1) if c in I[s]]); o.append('%d-%d: %.3f s, it %.0f %.0f, solves %.1f %.1f'%(*w,np.median(v),g(2,0),g(3,0),g(2,1),g(3,1)))
    print(a,'|',' | '.join(o))
h={a:{} for a in('fsd1','fsd2')}
h['fsd1']=rd('runs/fsd1/t9l62.user.hst'); h['fsd2']=rd(S+'facesurf_1210/runs/fsd2/t9l62.user.hst'); h['fsd2'].update(rd('runs/fsd2L/t9l62.user.hst'))
for k,n in((3,'L_mid'),(5,'L_top')): print(n,'fsd1/fsd2 - 1 (%) at 10 40 80 120',' '.join('%+.4f'%(100*(h['fsd1'][c][k]/h['fsd2'][c][k]-1)) for c in(10,40,80,119) if c in h['fsd1'] and c in h['fsd2']))
