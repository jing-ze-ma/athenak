# 09ga: f8size args + FACE ; opaque cells chi dr > 3, thin faces (neighbour chi dx < .3), light leaving / entering
import contextlib,io,sys,numpy as np
FC=sys.argv.pop()
with contextlib.redirect_stdout(io.StringIO()) as o: exec(compile(open('f8size.py').read(),'f8size','exec'))
fc=vett.read_bin(FC); assert fc['cycle']==v['cycle']; print(o.getvalue().split('\n')[0][:90]); me=deck['mesh']; n3,n2,n1=d.shape; x2a=float(me['x2min']); dth=(float(me['x2max'])-x2a)/n2; dph=(float(me['x3max'])-float(me['x3min']))/n3; thf=x2a+np.arange(n2+1)*dth; th=.5*(thf[1:]+thf[:-1]); dmu=np.cos(thf[:-1])-np.cos(thf[1:]); rc=.5*(rf[1:]+rf[:-1]); ring=(rf[1:]**2-rf[:-1]**2)/2
a=4/3*G(h,'velx'); gl=dr[1:]/(dr[1:]+dr[:-1]); m=lambda q:gl*q[...,:-1]+(1-gl)*q[...,1:]; e1=fc['vet_ex1'].astype(float); e1[...,1:]-=m(a)*m(E); om=dmu[None,:,None]*dph; L1=e1*rf[:-1]**2*om; up=np.zeros_like(L1); up[...,:-1]=L1[...,1:]
L2=fc['vet_fx2'].astype(float)*(np.sin(thf[:-1])*dph)[None,:,None]*ring; u2=np.roll(L2,-1,1); L3=fc['vet_fx3'].astype(float)*dth*ring; u3=np.roll(L3,-1,0)
tt=chi*rc*dth; tp=chi*rc*np.sin(th)[None,:,None]*dph; inf=np.full(d.shape[:2]+(1,),9.)
thin=[np.concatenate([inf,t[...,:-1]],-1)<.3,np.concatenate([t[...,1:],inf],-1)<.3,np.roll(tt,1,1)<.3,np.roll(tt,-1,1)<.3,np.roll(tp,1,0)<.3,np.roll(tp,-1,0)<.3]; out=[-L1,up,-L2,u2,-L3,u3]   # > 0: leaves the cell
op=(t>3); op[...,0]=False; op[...,-1]=False; T6=np.stack([q[op] for q in thin]); O6=np.stack([q[op] for q in out]); n=T6.sum(0); en=(T6&(O6<0)).sum(0); FA=(np.abs(O6)*T6).sum(0); FE=(np.abs(O6)*(T6&(O6<0))).sum(0); ms=np.where(good,np.abs(miss),0)[op]; b=n>0; S,Mt=FA.sum(),ms[b].sum()
print(f'opaque cells {op.sum()}, with a thin face {b.sum()}; sum |F A| over thin faces {S:.3e}; |miss| of these cells {Mt:.3e}')
for lab,w,tot in(('cells',np.ones(len(n)),b.sum()),('|F A|',FA,S),('|miss|',ms,Mt)): print(f'  share of {lab} (%): rows thin 1 | 2 | 3+, columns entering 0 | 1 | 2+:',' || '.join(' '.join(f'{100*w[a_&c_].sum()/tot:.3f}' for c_ in(en==0,en==1,en>=2)) for a_ in(n==1,n==2,n>=3)))
print('  numbers of cells:',' || '.join(' '.join(str(int((a_&c_).sum())) for c_ in(en==0,en==1,en>=2)) for a_ in(n==1,n==2,n>=3)))
k=b&(en>0); print(f'  any entering thin face: cells {k.sum()} ({100*k.sum()/b.sum():.2f} %), |F A| of these cells {100*FA[k].sum()/S:.2f} %, the entering faces alone {100*FE.sum()/S:.2f} %, |miss| {100*ms[k].sum()/Mt:.2f} %')
print('  entering, by face r- r+ th- th+ ph- ph+:',[int((T6[q]&(O6[q]<0)).sum()) for q in range(6)],'thin faces:',[int(T6[q].sum()) for q in range(6)])
ed=np.zeros(len(n),bool); fe=np.zeros(len(n))
for p in range(6):
    for q in range(6):
        if p//2!=q//2: z=T6[p]&T6[q]&(O6[p]<0)&(O6[q]>0); ed|=z
print(f'  >= 2 thin faces: {int((n>=2).sum())}; of these with an entering and a leaving thin face that share an edge: {int(ed.sum())}, |F A| {100*FA[ed].sum()/S:.3f} %; lone cells (thin on 5 or 6 faces): {int((n>=5).sum())}')
