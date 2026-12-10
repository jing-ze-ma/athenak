# 09fp 1, 2: f8size args + DT
import contextlib,io,sys,numpy as np
DT=float(sys.argv.pop()); 
with contextlib.redirect_stdout(io.StringIO()) as o: exec(compile(open('f8size.py').read(),'f8size','exec'))
print(o.getvalue().split('\n')[0][:100],'| dt',DT); me=deck['mesh']; n3,n2,n1=d.shape; dth=(float(me['x2max'])-float(me['x2min']))/n2; dph=(float(me['x3max'])-float(me['x3min']))/n3; th=float(me['x2min'])+(np.arange(n2)+.5)*dth; rc=.5*(rf[1:]+rf[:-1]); eg=G(h,'eint')
f=np.zeros(d.shape,bool); f[...,:-1]=(t[...,:-1]>3)&(t[...,1:]<.3); f[...,0]=False; nu=.2928932*c*DT/dr; Hh=eg/(4*E); x=t*(1+Hh)/nu; tt=chi*rc*dth; tp=chi*rc*np.sin(th)[None,:,None]*dph
thin=np.zeros(d.shape,np.int8)
for q,ax in((tt,1),(tp,0)):
    for s in(1,-1): thin+=(np.roll(q,s,ax)<.3)
p=lambda z:'%.3g (%.3g - %.3g), largest %.3g'%(*np.percentile(z,(50,16,84)),z.max())
for nm,s in(('all',f),('own depth 30 - 1000',f&(T>30)&(T<=1e3)),('own depth 0.01 - 30',f&(T<=30))):
    n=int(s.sum())
    if not n: print(nm,0); continue
    X,M=x[s],miss[s]; ok=good[s]; tot=M[ok].sum(); sh=lambda k:f'{100*k.mean():.2f} % of the cells, {100*M[ok&k].sum()/tot:+.1f} % of the miss'
    print(f'== {nm}: cells {n} ({100*n/d.size:.3f} % of all), missing {100*tot/force[s][ok].sum():+.2f} % | x > 2: {sh(X>2)} | > 1: {sh(X>1)} | > 0.2: {sh(X>.2)}'); print('   x',p(X),'| t',p(t[s]),'| H',p(Hh[s]),'| nu',p(np.broadcast_to(nu,d.shape)[s])); print('   thin sides in theta, phi (0..4):',' '.join(f'{k}: {100*(thin[s]==k).mean():.1f} % (miss {100*M[ok&(thin[s]==k)].sum()/tot:+.1f} %)' for k in range(5)))
