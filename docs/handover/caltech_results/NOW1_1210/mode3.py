import numpy as np
A={}
for a in('fsd1','now1'):
    z=np.load(f'seam_{a}.npz'); E=np.log(z['vet_e_vet_e'].astype(float)); n=z['vet_e_cycles']-32253; w=np.exp(-2j*np.pi*n/3)[:,None,None,None]; o=[]; P=[]
    for s in range(0,len(n)-11,12):
        x=E[s:s+12]; t=np.arange(12)-5.5; x=x-x.mean(0)-t[:,None,None,None]*(t[:,None,None,None]*x).sum(0)/(t**2).sum(); c=np.abs((x*w[s:s+12]).mean(0))*2; c2=np.abs((x*((-1.)**n[s:s+12])[:,None,None,None]).mean(0)); i=np.unravel_index(c.argmax(),c.shape); o.append((n[s],c.max(),np.sqrt((c**2).mean()),c2.max(),(int(i[0]+8),int((i[1]+242)%256),int(i[2]+402)))); P.append(c)
    A[a]=P; print(a,'cycles from | period-3 amplitude of ln E largest, rms | period-2 largest | where'); [print('   %d %.2e %.2e %.2e %s'%q) for q in o]
    r=np.array([q[2] for q in o]); m=np.array([q[0] for q in o]); 
    for lo,hi in((161,215),(215,300)): s=(m>=lo)&(m<hi); g=np.polyfit(m[s],np.log(r[s]),1)[0]; print('   growth of the rms over cycles %d-%d: factor %.2f per 10 cycles'%(lo,hi,np.exp(10*g)))
c=np.corrcoef(A['fsd1'][-1].ravel(),A['now1'][-1].ravel())[0,1]; print('same pattern? correlation of the two amplitude maps, last window: %.2f; fsd1 cycles ~197 against now1 last: %.2f'%(c,np.corrcoef(A['fsd1'][3].ravel(),A['now1'][-1].ravel())[0,1]))
