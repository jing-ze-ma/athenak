import numpy as np
z=np.load('/resnick/scratch/jingze/basegrow_1209/hst.npz'); out=[]
for s in('m35mms__C3_Ctrunk','m35mms__c1_lumr'):
    a=z[s];t=a[:,0];k=a[:,7];K0=k[(t>1e5)&(t<5e5)]; m=K0.mean()
    b=np.arange(0,t[-1],1e4); kb=np.array([k[(t>=x)&(t<x+1e4)].mean() for x in b])
    r=[f'{s}: plateau 1e5..5e5 mean {m:.3e} std {K0.std():.2e}; max {kb.max():.3e} at t={b[kb.argmax()]+5e3:.3e}; first 1e4-s bin after 4e5 that stays above 1.3x plateau:'+f' {b[[i for i in range(len(b)) if b[i]>4e5 and (kb[i:i+20]>1.3*m).all()][0]]:.2e}']
    for lo,hi in((5.5e5,6.5e5),(6.5e5,7.2e5),(7.2e5,8e5),(6.8e5,8.64e5)):
        q=(t>lo)&(t<hi); 
        for sub in(0,m):
            y=np.log(np.maximum(k[q]-sub,1e36)); p,c=np.polyfit(t[q],y,1,cov=True); r.append(f'  fit {lo:.2e}-{hi:.2e} {"plateau subtracted" if sub else "raw":18s} KE e-fold {1/p[0]:.3e} s')
    q=t>9.2e5
    if q.any():
        q&=t<1.0e6; p=np.polyfit(t[q],np.log(k[q]-m),1); r.append(f'  decay 9.2e5-1.0e6 (plateau subtracted) KE e-fold {1/p[0]:.3e} s')
    out+=r
open('/resnick/scratch/jingze/basegrow_1209/out/hst_m35mms_fits.txt','w').write('\n'.join(out)+'\n'); print('\n'.join(out))
