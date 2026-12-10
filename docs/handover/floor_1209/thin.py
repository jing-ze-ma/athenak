#!/usr/bin/env python3
# thin.py DUMP...: gas above tau 1 (kappa .34) in bsg's hydro_w dumps (2:1 layers): floors used, share at the floor, tau, |v_r|, T, rho(r).  AVGMESH, reads only
import sys,os,re,numpy as np
k=.34; TU=7.4568864364e-9
for f in sys.argv[1:]:
    par={}; fp=open(f,'rb'); fp.readline(); n=int(fp.readline().split(b'=')[-1])
    for _ in range(n-1):
        a=fp.readline().decode().split('='); par[a[0].strip()]=a[1].strip()
    fp.readline(); fp.readline(); hd=fp.read(int(fp.readline().split(b'=')[-1])).decode()
    df,pf=[float(re.search(r'^%s *= *(\S+)'%q,hd,re.M).group(1)) for q in('dfloor','pfloor')]
    sz=os.fstat(fp.fileno()).st_size; B=[]
    while fp.tell()<sz:
        q=np.frombuffer(fp.read(24),np.int32); fp.read(16); ex=np.frombuffer(fp.read(48),np.float64); n1,n2,n3=q[1]-q[0]+1,q[3]-q[2]+1,q[5]-q[4]+1
        x=np.frombuffer(fp.read((2*(n1+n2+n3)+3)*8),np.float64); B.append((ex,x[:n1+1],np.fromfile(fp,np.float64 if par['size of variable']=='8' else np.float32,n1*n2*n3*5).reshape(5,n3,n2,n1)))
    E=np.array([b[0] for b in B]); t0,t1,p0,p1=E[:,2].min(),E[:,3].max(),E[:,4].min(),E[:,5].max(); N=256; G=[];R=[]; nc=nf=0
    for s in sorted(set(E[:,0])):
        bb=[b for b in B if b[0][0]==s]; g=np.zeros((3,N,N,len(bb[0][1])-1)); R.append(bb[0][1])
        for ex,_,a in bb:
            j0,j1=[round((ex[i]-t0)/(t1-t0)*N) for i in(2,3)]; m0,m1=[round((ex[i]-p0)/(p1-p0)*N) for i in(4,5)]; z=(j1-j0)//a.shape[2]
            g[:,m0:m1,j0:j1]=a[[0,1,4]].repeat(z,1).repeat(z,2); nc+=a[0].size; nf+=(a[0]<2*df).sum()
        G.append(g)
    rf=np.concatenate([R[0]]+[r[1:] for r in R[1:]]); r=.5*(rf[1:]+rf[:-1]); dr=np.diff(rf); d,v,e=np.concatenate(G,3); T=e/d*2/3*TU; fl=d<2*df
    top=np.cumsum((k*d*dr)[...,::-1],2)[...,::-1]<1; I=np.broadcast_to(r,d.shape)
    print('%s cycle %s t %s dfloor %g pfloor %g'%(f,par['cycle'],par['time'],df,pf)); print(' cells < 2 dfloor: %.4f of all, %.4f above tau 1; their tau mean %.3g; r(tau 1) mean %.4g cm'%(nf/nc,fl[top].mean(),(k*d*dr*fl).sum(2).mean(),np.where(top,r,9e99).min(2).mean()))
    for n,m in(('above tau 1',top),('at the floor',fl)):
        if m.any(): i=abs(np.where(m,v,0)).argmax(); j=np.where(m,T,0).argmax(); print(' %s: |v_r| max %.1f km/s at r %.4g (rho %.2g), rms %.2f, mean %.2f | T max %.4g K at r %.4g (rho %.2g), median %.4g, min %.4g'%(n,abs(v.flat[i])/1e5,I.flat[i],d.flat[i],np.sqrt((v[m]**2).mean())/1e5,v[m].mean()/1e5,T.flat[j],I.flat[j],d.flat[j],np.median(T[m]),T[m].min()))
    for i in range(144,256,8): print('  r %.4e rho mean %.3g median %.3g min %.3g  v_r mean %.2f rms %.2f km/s  T median %.4g  at floor %.3f'%(r[i],d[...,i].mean(),np.median(d[...,i]),d[...,i].min(),v[...,i].mean()/1e5,np.sqrt((v[...,i]**2).mean())/1e5,np.median(T[...,i]),fl[...,i].mean()))
