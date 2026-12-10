# work.py RUNDIR..: cycles 20-59: solves, linear iterations per cycle (CLEAN lines), s/cycle, and s per iteration from the cycle times
import re,sys
def me(x): x=list(x); return sum(x)/len(x)
for d in sys.argv[1:]:
    L=open(d+'/run.log').read(); t={int(c):float(e) for e,c in re.findall(r'elapsed=(\S+) cycle=(\d+)',L)}; c0=min(t)+20; c1=max(t)-1
    W={}
    for c,s,it,su,so in re.findall(r'^CLEAN cycle (\d+) t2s (\d) it (\d+) \(sum (\d+)\).*? solves (\d+)',L,re.M):
        w=W.setdefault(int(c),[0,0,0]); w[0]+=int(su); w[1]+=int(so); w[2]+=int(it)
    C=[c for c in range(c0,c1) if c in W and c+1 in t]; T=[t[c+1]-t[c] for c in C]; I=[W[c] for c in C]; S=[w[0] for w in I]
    if not C: print(d,'no cycles'); continue
    a,b=me(S),me(T); v=sum((x-a)**2 for x in S); k=sum((x-a)*(y-b) for x,y in zip(S,T))/v if v else 0
    f=re.findall(r'limited cells=(\d+) max rounds=(\d+)',L); print('%-26s s/cycle %.4f | lin. iterations/cycle %.2f solves %.2f | fit: %.4f + %.5f s per iteration | retries %d limited %s'%(d[-26:],b,a,me(w[1] for w in I),b-k*a,k,L.count('DT_RETRY cycle'),f[:1]))
