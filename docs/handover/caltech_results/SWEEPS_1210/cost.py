import re,sys,numpy as np
for a in sys.argv[1:]:
    L=open(f'runs/{a}/log').read(); t={int(c)-32253:float(e) for e,c in re.findall(r'^elapsed=(\S+) cycle=(\d+)',L,re.M)}; s=(t[23]-t[4])/19; o=[]
    for k in('2','3'): q=[(int(x),int(n)) for c,x,n in re.findall(r'^CLEAN cycle (\d+) t2s '+k+r' it \d+ \(sum (\d+)\).*solves (\d+)',L,re.M) if int(c)-32253>=4]; o.append('t2s %s: iterations %.1f solves %.2f'%(k,np.mean([i[0] for i in q]),np.mean([i[1] for i in q])))
    print(a,'s/cycle over cycles 5-23 %.3f (the last cycle holds the dumps)'%s,'|',' | '.join(o),'| GNSW lines',L.count('CLEAN GNSW'),'CW',L.count('CLEAN WARNING'),'RETRY',len(re.findall('^DT_RETRY',L,re.M)))
