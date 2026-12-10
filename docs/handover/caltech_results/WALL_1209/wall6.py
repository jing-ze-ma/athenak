# 09gn: lateral stress term S = -(c/chi) (1/r) d_theta(D12 E) at the theta walls, t9l62 probe dump cycle 32059
import sys,numpy as np; sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
A='../runs/t9p/bin/t9l62'; x=vett.read_bin(A+'.vet.00274.bin'); f=vett.read_bin(A+'.vet_face.00001.bin'); t=vett.read_bin(A+'.vet_vet.00065.bin'); assert len({x['cycle'],f['cycle'],t['cycle']})==1; print('cycle',x['cycle'],'fields',[k for k in t if k.startswith('vet_')])
c=2.99792458e10; D=lambda q,k:q[k].astype(float); E=D(x,'vet_e'); chi=D(x,'vet_chi'); ex=D(f,'vet_ex1'); P=lambda k:D(t,'vet_d'+k)*E; n3,n2,n1=E.shape; rf=np.asarray(x['_x1f'],float); r=.5*(rf[1:]+rf[:-1]); dr=np.diff(rf); thf=np.pi/4+np.arange(n2+1)*np.pi/2/n2; th=.5*(thf[1:]+thf[:-1]); dth=thf[1]-thf[0]; dph=np.pi/n3; sn=np.sin(th)[None,:,None]
P12=P('12'); P13=P('13'); P11=P('11'); tau=np.cumsum((chi.mean((0,1))*dr)[::-1])[::-1]
gth=(np.roll(P12,-1,1)-np.roll(P12,1,1))/(2*dth*r)            # centred, across the wrap as copied
A2=np.sin(thf); V2=np.cos(thf[:-1])-np.cos(thf[1:]); up=np.roll(P12,-1,1)-P12; dn=P12-np.roll(P12,1,1)
gthY=.5*(A2[1:][None,:,None]*up+A2[:-1][None,:,None]*dn)/(V2[None,:,None]*r)   # the code's sums Y (area/volume)
gph=(np.roll(P13,-1,0)-np.roll(P13,1,0))/(2*dph*r*sn); cot=P12/np.tan(th)[None,:,None]/r
def face(q): o=np.zeros_like(q); o[...,1:]=.5*(q[...,1:]+q[...,:-1]); return o
cf=np.ones_like(chi); cf[...,1:]=(chi[...,1:]*dr[1:]+chi[...,:-1]*dr[:-1])/(dr[1:]+dr[:-1])
grr=np.zeros_like(E); grr[...,1:]=np.diff(P11,axis=2)/np.diff(r); K={'S theta, cell, centred':-c/chi*gth,'S theta, x1 face, code sums':-c/cf*face(gthY),'phi part, x1 face':-c/cf*face(gph),'radial part d(D11E)/dr + (3 D11-1)E/r, x1 face':-c/cf*(grr+face((3*P11-E)/r)),'cot(theta) D12 E/r, x1 face (not in the sums)':-c/cf*face(cot),'vet_ex1':ex}
mid=slice(n2//4,3*n2//4); rows=[0,1,2,n2-3,n2-2,n2-1]; W=(('low',0,1),('high',n2-1,n2-2),('middle',128,129))
for lo,hi in((3,10),(1,3)):
    s=np.where((tau>lo)&(tau<=hi))[0]; print(f'== tau {lo}-{hi}, {len(s)} shells: lo1 lo2 lo3 | hi3 hi2 hi1 | middle')
    for k,q in K.items(): z=[q[:,j][:,s].mean() for j in rows]; print(f'  {k:50s}',' '.join('%+.3e'%v for v in z[:3]),'|',' '.join('%+.3e'%v for v in z[3:]),'| %+.3e'%q[:,mid][...,s].mean())
    for k,q in K.items():
        if k=='vet_ex1': continue
        for nm,a,b in W:
            e=ex[:,a][:,s]-ex[:,b][:,s]; d=q[:,a][:,s]-q[:,b][:,s]; u,v=d.mean(1),e.mean(1); print(f'  {k[:30]:30s} {nm:6s} share of the excess {d.mean()/e.mean():+.3f} | columns: slope excess on S {np.polyfit(u,v,1)[0]:+.2f} corr {np.corrcoef(u,v)[0,1]:+.2f} | cells: slope {np.polyfit(d.ravel(),e.ravel(),1)[0]:+.2f} corr {np.corrcoef(d.ravel(),e.ravel())[0,1]:+.2f}')
    for nm,a,b in W:
        tt=(cf*dr)[:,a][:,s]; g=np.digitize(tt.ravel(),[.003,.01,.03,.1,.3]); e=(ex[:,a][:,s]-ex[:,b][:,s]).ravel(); q=K['S theta, x1 face, code sums']; d=(q[:,a][:,s]-q[:,b][:,s]).ravel(); print(f'  by chi dr <.003 .003-.01 .01-.03 .03-.1 .1-.3 >.3, {nm}: excess | S theta:',' ; '.join('%.2e | %.2e (n %d, corr %.2f)'%(e[g==k].mean(),d[g==k].mean(),(g==k).sum(),np.corrcoef(e[g==k],d[g==k])[0,1]) if (g==k).sum()>2 else '-' for k in range(6)))
    d12=D(t,'vet_d12')[...,s]; w=1/chi[...,s]
    def J(a,b): z=d12[:,a]-d12[:,b]; y=.5*(w[:,a]+w[:,b]); return '%+.2e rms %.2e, 1/chi weighted %+.2e'%(z.mean(),np.sqrt((z**2).mean()),(z*y).sum()/y.sum())
    print('  D12 jump across the wrap (lo1 - hi1):',J(0,n2-1)); print('  lo2 - lo1:',J(1,0),'| hi1 - hi2:',J(n2-1,n2-2)); z=np.diff(d12[:,mid],axis=1); y=.5*(w[:,mid][:,1:]+w[:,mid][:,:-1]); print('  middle neighbours: %+.2e rms %.2e, 1/chi weighted %+.2e; spread over the middle row pairs of the mean %.2e, of the weighted %.2e'%(z.mean(),np.sqrt((z**2).mean()),(z*y).sum()/y.sum(),z.mean((0,2)).std(),((z*y).sum((0,2))/y.sum((0,2))).std()))
