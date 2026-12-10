import re,statistics as st
W='/resnick/scratch/jingze/floor_1209/runs/'; D={}
for a in('OLD','NEW'):
    L=[open(f'{W}{a}/log{p}',errors='replace').read() for p in(1,2)]; u=[[*map(float,l.split())] for l in open(f'{W}{a}/bsg3d.user.hst') if l[0]!='#']; h=[[*map(float,l.split())] for l in open(f'{W}{a}/bsg3d.hydro.hst') if l[0]!='#']; D[a]=(u,h)
    for p,t in zip((1,2),L):
        e=[(float(x),int(c),float(s),float(d)) for x,c,s,d in re.findall(r'^elapsed=(\S+) cycle=(\d+) time=(\S+) dt=(\S+)',t,re.M)]; dt=[q[3] for q in e]; C=re.findall(r'^CLEAN cycle (\d+) t2s (\d+) it (\d+) \(sum (\d+)\).* solves (\d+)',t,re.M)
        i0=next(i for i,q in enumerate(e) if q[1]>=e[0][1]+20); print(a,'part',p,'cycles',e[0][1],'-',e[-1][1],'t',e[0][2],e[-1][2],'| CW',t.count('CLEAN WARNING'),'DT_RETRY',len(re.findall('^DT_RETRY',t,re.M)),'failed',len(re.findall(r'stage solve failed|not converged|FATAL',t)),'fallbacks',re.findall(r'stage fallbacks=(\d+)',t)[-1:],'| dt min %.3f median %.3f'%(min(dt),st.median(dt)),'| star s per wall s %.2f'%((e[-2][2]-e[i0][2])/(e[-2][0]-e[i0][0])),'whole %.2f'%((e[-1][2]-e[0][2])/(e[-1][0]-e[0][0])),'| it/stage %.2f'%(sum(int(q[3]) for q in C)/len(C)))
        print('    ',[q[:260] for q in re.findall(r'vet-positivity:.*',t)[-1:]]); print('    dfloor lines',len(re.findall('dfloor_flux',t)),[q[:300] for q in re.findall(r'^.*dfloor_flux.*$',t,re.M)[-1:]])
for p,(lo,hi) in(('part 1, last 3e4 s',(2.0e5,2.3e5)),('part 2, last 3e4 s',(2.3e5,2.6e5))):
    m={a:st.mean(z[5] for z in D[a][0] if lo<z[0]<=hi) for a in D}; print('mean L_top',p,m,'NEW/OLD-1 %.2e'%(m['NEW']/m['OLD']-1))
