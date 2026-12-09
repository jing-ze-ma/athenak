import numpy as np,glob,sys
B='/resnick/scratch/jingze/basegrow_1209/red2/'
tags=sys.argv[1].split(','); t0,t1=float(sys.argv[2]),float(sys.argv[3]); NM=int(sys.argv[4]); rank=int(sys.argv[5])
fs={}
for tg in tags:
    for f in glob.glob(B+tg+'/*.npz'): fs[int(f[-9:-4])]=f
ks=[k for k in sorted(fs) if t0<=1800*k<=t1]; d=np.diff(ks); st=int(np.median(d)); ks=[k for k in ks if k%st==0]; print('dumps',ks[0],ks[-1],'step',st,'n',len(ks))
Z=[np.load(fs[k]) for k in ks]; t=np.array([float(z['t']) for z in Z]); kp=np.r_[0:33,-32:0]
V=np.array([z['g_vr'] for z in Z]); kh=np.hypot(kp[:,None],np.arange(33)[None])
P=(abs(V[...,10:60])**2).mean((0,3)); P[kh<12]=0; P[33:,0]=0; P[kh>32]=0
o=np.argsort(P.ravel())[::-1][:NM]; print('share of band power in listed modes',P.ravel()[o].sum()/P.sum())
F=['vr','vt','vp','rho','p','E','F']; res={}
for q in o:
    a,b=q//33,q%33; X=np.array([np.concatenate([z['g_'+f][a,b] for f in F]) for z in Z]).astype(complex)  # time x (7*140)
    xm=np.load(fs[ks[0]]); sc=np.concatenate([np.full(140,abs(X[:,i*140:(i+1)*140]).max()) for i in range(7)]); Y=X/sc
    # delay embed x3
    D=6//st if st<4 else 1; H=np.concatenate([Y[i*D:len(Y)-2*D+i*D] for i in range(3)],1); A,C=H[:-1].T,H[1:].T
    U,s,W=np.linalg.svd(A,full_matrices=False); r=rank; At=U[:,:r].conj().T@C@W[:r].conj().T/s[:r]; lam,w=np.linalg.eig(At); dt=(t[-1]-t[0])/(len(t)-1); sig=np.log(lam)/dt
    ph=C@W[:r].conj().T/s[:r]@w; T=np.exp(np.outer(t-t[len(t)//2],sig)); am=np.linalg.lstsq(T,Y,rcond=None)[0]; err=np.linalg.norm(Y-T@am)/np.linalg.norm(Y)
    e=np.linalg.norm(am,axis=1); j=np.argsort(-e)
    print(f'(kth {b},kph {kp[a]}) kh {kh[a,b]:.1f} fit err {err:.2e}:',' '.join(f'[{sig[n].real:+.2e},{sig[n].imag:+.3e} a{e[n]/e.max():.2f}]' for n in j[:rank]))
    res[(int(b),int(kp[a]))]=(sig[j],(am*sc)[j])
import pickle; pickle.dump(res,open(f'/resnick/scratch/jingze/basegrow_1209/dmd_{tags[-1]}_{int(t0)}.pkl','wb'))
