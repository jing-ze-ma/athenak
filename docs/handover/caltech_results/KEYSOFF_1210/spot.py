import numpy as np
def amp(E,n,p):
    o=[]
    for s in range(0,len(n)-11,12):
        x=E[s:s+12]; t=np.arange(12)-5.5; x=x-x.mean(0)-t[:,None,None,None]*(t[:,None,None,None]*x).sum(0)/(t**2).sum(); c=np.abs((x*np.exp(-2j*np.pi*n[s:s+12]/p)[:,None,None,None]).mean(0))*(2 if p!=2 else 1); i=np.unravel_index(c.argmax(),c.shape); o.append('%d: %.1e at %s'%(n[s],c.max(),tuple(int(v) for v in np.array(i)+B)))
    return ' | '.join(o)
B=np.array([18,44,407])
for a in('fsd1','now1','a0','aK'):
    z=np.load(f'spot2_{a}.npz'); E=np.log(z['vet_e_vet_e'].astype(float)); n=z['vet_e_cycles']-32253; st=np.abs(np.diff(E,axis=0)).reshape(len(n)-1,-1).max(1); print(a,'second spot, largest step by 20 cycles:',' '.join('%d: %.3f'%(n[s+1],st[s:s+20].max()) for s in range(0,len(st),20)))
    for p in(2,3,4): print('   period',p,amp(E,n,p)[:620])
