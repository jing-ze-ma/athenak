# 09ft: f8size args + FACE DT FLIPRUN C0
import contextlib,io,sys,glob,re,numpy as np
c0=int(sys.argv.pop()); fr=sys.argv.pop(); DT=float(sys.argv.pop()); FC=sys.argv.pop()
with contextlib.redirect_stdout(io.StringIO()) as o: exec(compile(open('f8size.py').read(),'f8size','exec'))
fc=vett.read_bin(FC); assert fc['cycle']==v['cycle'],(fc['cycle'],v['cycle'])
print(o.getvalue().split('\n')[0][:90],'| face file',FC.split('/')[-1],'cycle',fc['cycle']); me=deck['mesh']; n3,n2,n1=d.shape; x2a=float(me['x2min']); dth=(float(me['x2max'])-x2a)/n2; dph=(float(me['x3max'])-float(me['x3min']))/n3; thf=x2a+np.arange(n2+1)*dth; dmu=np.cos(thf[:-1])-np.cos(thf[1:]); A1=lambda i:rf[i]**2; ring=(rf[1:]**2-rf[:-1]**2)/2
al={}; Es={}
for f_ in sorted(glob.glob(f'../runs/{fr}/bin/*.vet.0*.bin')): n=int(re.findall(r'cycle=?\s*=?\s*(\d+)',open(f_,'rb').read(400).decode('latin1'))[0])-c0; Es[n]=vett.read_bin(f_)['vet_e']
s=sum((-1)**n*np.log(Es[n]/Es[n-1]) for n in range(5,13))/8; s-=np.median(s.reshape(-1,n1),0); flip=np.abs(s)>.05; del Es
f=np.zeros(d.shape,bool); f[...,:-1]=(t[...,:-1]>3)&(t[...,1:]<.3); f[...,0]=False; nf=int((f&flip).sum()); f&=~flip&good; x=t*(1+G(h,'eint')/(4*E))/(.2928932*c*DT/dr)
fi=fc['vet_fx1'].astype(float); fo=fc['vet_fx1o'].astype(float); ei=fc['vet_ex1'].astype(float); eo=np.empty_like(ei); eo[...,:-1]=ei[...,1:]; eo[...,-1]=np.nan; a=4/3*G(h,'velx'); gl=dr[1:]/(dr[1:]+dr[:-1]); m=lambda q:gl*q[...,:-1]+(1-gl)*q[...,1:]; af=np.zeros_like(ei); af[...,1:]=m(a)*m(E); ci=ei-af; co=np.empty_like(ci); co[...,:-1]=ci[...,1:]; co[...,-1]=np.nan
print('check, deep cells: median fx1/(ex1 - adv)',float(np.median((fi/ci)[...,(Ts if Ts.ndim==1 else Ts)>1e2 if Ts.ndim==1 else slice(5,60)])),'median fx1/ex1',float(np.median((fi/ei)[...,5:60])))
W2=np.sin(thf)*dph; l2=fc['vet_fx2'].astype(float)*W2[None,:-1,None]; l2n=np.roll(fc['vet_fx2'].astype(float),-1,1)*np.roll(W2[:-1],-1)[None,:,None]; l2n[:,-1]=fc['vet_fx2'][:,0].astype(float)*W2[-1]; l3=fc['vet_fx3'].astype(float)*dth; lat=((l2-l2n)+(l3-np.roll(l3,-1,0)))*ring; om=dmu[None,:,None]*dph
M=miss[f]; X=x[f]; Wt=np.abs(M); print(f'cliff cells {f.sum()} (left out, flipping: {nf}); x > 2: {(X>2).sum()}; miss weight: sum {M.sum():.3e}, |miss| {Wt.sum():.3e}')
def wq(q,w,p): i=np.argsort(q); c_=np.cumsum(w[i]); return [float(q[i][min(np.searchsorted(c_,z*c_[-1]),len(q)-1)]) for z in p]
for nm,I,O in(('energy flux ex1 less 4/3 v E at the face (comoving)',ci,co),('face momentum flux fx1 (comoving)',fi,fo),('energy flux ex1 as dumped (lab)',ei,eo)):
    Ai,Ao=rf[:-1]**2,rf[1:]**2; net=I*Ai-O*Ao; out=O*Ao
    for lb,N in(('radial',net),('with lateral faces (fx2, fx3)',net+lat/om)):
        q=np.abs(N/out)[f]; k=X>2; R=np.where(k,(1-2/np.maximum(X,2))*q/3,0)
        print(f"  {nm}, {lb}: |q| median, 84, 99 %: all {' '.join('%.3g'%z for z in np.percentile(q,(50,84,99)))} | x > 2 {' '.join('%.3g'%z for z in np.percentile(q[k],(50,84,99))) if k.any() else '-'} | miss-weighted all {' '.join('%.3g'%z for z in wq(q,Wt,(.5,.84,.99)))} | x > 2 {' '.join('%.3g'%z for z in wq(q[k],Wt[k],(.5,.84,.99))) if k.any() else '-'} | RULE number, weight |miss|: {(R*Wt).sum()/Wt.sum():.4f}, signed miss: {(R*M).sum()/M.sum():.4f}; share of cells with out < 0: {(out[f]<=0).mean():.4f}")
