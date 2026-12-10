import numpy as np
A=np.load('t9p_cells.npz'); n=A['cycle']; u=[i for i in range(len(n)) if i==0 or n[i]!=n[i-1]]; n=n[u]; G={k:(A[k][u] if A[k].shape[:1]==(len(A['cycle']),) and k!='cells_kji' else A[k]) for k in A.files}
alt=lambda q:abs(np.mean([(-1)**n[m]*(q[m]-q[m-1]) for m in range(1,len(n)) if n[m]>=3])); f='w1m w1p w2m w2p w3m w3p'.split(); c=dict(w=0,ph=0,thin=0,all3=0,kR=0,kP=0,both=0,small=0); r=[]
for a in range(21):
    wa=[alt(G['vet_'+q][:,a,0]) for q in f]; b=int(np.argmax(wa)); nb=[2,1,4,3,6,5][b]; t=['tau_r','tau_r','tau_th','tau_th','tau_ph','tau_ph'][b]; e,w=G['vet_e'][:,a,0],G['vet_'+f[b]][:,a,0]; ph=all((e[m]-e[m-1])*(w[m]-w[m-1])<0 for m in range(1,len(n))); d0,d1=G[t][-1,a,0],G[t][-1,a,nb]; th=d0>3 and d1<.3; kR,kP=[np.expm1(alt(np.log(G[q][:,a,0]))) for q in('kappa_R','kappa_P')]
    c['w']+=wa[b]>.005; c['ph']+=ph; c['thin']+=th; c['all3']+=(wa[b]>.005 and ph and th); c['kR']+=kR>=.1; c['kP']+=kP>=.1; c['small']+=(kR<.1 and kP<.1); r.append((f[b],wa[b],d0,d1,kR,kP,float(G['S'][-1,a,nb]/G['vet_jr'][-1,a,nb])))
print('cycles',n.tolist(),c); print('faces',[q[0] for q in r]); print('w alt min/med/max',np.percentile([q[1] for q in r],(0,50,100)),'kR',np.percentile([q[4] for q in r],(0,50,100)),'kP',np.percentile([q[5] for q in r],(0,50,100)),'thin depth > .3:',sum(q[3]>.3 for q in r))
