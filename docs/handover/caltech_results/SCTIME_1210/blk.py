import re,sys,numpy as np
c0=32253; S={}
for a in sys.argv[1:]:
    L=open(f'runs/{a}/log').read(); R=re.findall(r'^elapsed=(\S+) cycle=(\d+) time=\S+ dt=(\S+)',L,re.M); t={int(c)-c0:float(e) for e,c,d in R}; dt={int(c)-c0:float(d) for e,c,d in R}; I={'2':{},'3':{}}
    for c,k,x,n in re.findall(r'^CLEAN cycle (\d+) t2s (\d) it \d+ \(sum (\d+)\).*solves (\d+)',L,re.M): I[k][int(c)-c0]=(int(x),int(n))
    m=lambda k,j,x,y:np.mean([I[k][q][j] for q in range(x,y) if q in I[k]]); f=lambda x,y:'%3d-%3d: s/cycle %.3f | iterations per cycle %.1f (stage 1 %.1f, 2 %.1f) | solves per stage %.2f %.2f | dt %.3f'%(x,y,(t[y]-t[x-1])/(y-x+1),m('2',0,x-1,y)+m('3',0,x-1,y),m('2',0,x-1,y),m('3',0,x-1,y),m('2',1,x-1,y),m('3',1,x-1,y),dt[y])
    print('==',a,'CW',L.count('CLEAN WARNING'),'RETRY',len(re.findall('^DT_RETRY',L,re.M))); h=max(t)
    for x in range(4,h,10): print('  ',f(x,min(x+9,119,h)))
    if h>=119: print('  ',f(64,91)); print('  ',f(92,119)); print('  ',f(64,119)); it=lambda x,y:m('2',0,x-1,y)+m('3',0,x-1,y); print('   iterations 92-119 over 64-91: %.4f'%(it(92,119)/it(64,91))); S[a]=(t[119]-t[63])/56
if len(S)==2: a,b=S; print('mean s/cycle over 64-119: %s / %s = %.4f'%(a,b,S[a]/S[b]))
