# 09ey/09ez: C1 probe: opaque 3|0.3 cliff cells; run as: tc1.py <f8size args>
import contextlib, io, os, sys
import numpy as np
with contextlib.redirect_stdout(io.StringIO()) as o:
    exec(compile(open('f8size.py').read(),'f8size','exec'))
print(o.getvalue().split('\n')[0])
c1=G(v,'vet_c1')/1.5; hj=np.sqrt(sum((G(v,'vet_g%d'%k)-G(v,'vet_u%d'%k))**2 for k in(1,2,3))); J=G(v,'vet_jr'); B=float(rv['arad'])*(gm1*G(h,'eint')/d)**4; ep=np.minimum(G(v,'vet_kpc'),1.); S=ep*B+(1-ep)*J; w1p=G(v,'vet_w1p')
td=t; ee=1-(1-ep)*(1-np.exp(-td)); gc=ee*c1
f=(t[...,:-1]>3)&(t[...,1:]<.3); q=lambda x:'%.3f (%.3f - %.3f)'%tuple(np.percentile(x,(50,16,84)))
for lo,hi in((30,1e3),(.01,30)):
    s=f&(T[...,:-1]>lo)&(T[...,:-1]<=hi); s[...,0]=False; O=lambda z:z[...,:-1][s]; N=lambda z:z[...,1:][s]; x=O(miss); p=lambda k:100*x[k].sum()/x.sum()
    print(f'== own depth {lo:g} - {hi:g}: cells {s.sum()} missing {100*x.sum()/O(force).sum():+.2f} %  | median (16 - 84 %)'); print('  C1/1.5    opaque',q(O(c1)),'| thin',q(N(c1))); print('  eps C1/1.5 (enters g) opaque',q(O(gc)),'| thin',q(N(gc))); print('  |H\'|/J   opaque',q(O(hj)),'| thin',q(N(hj))); print('  kappa_P/chi opaque',q(O(ep)),'| thin',q(N(ep))); print('  J/E       opaque',q(O(J/E)),'| thin',q(N(J/E))); print('  S/J       opaque',q(O(S/J)),'| thin',q(N(S/J))); print('  B/J       opaque',q(O(B/J)),'| thin',q(N(B/J))); print('  w of the face between, code\'s own',q(O(w1p)),'share of cells with w > 0: %.1f %%'%(100*(O(w1p)>0).mean()))
    print('  share of the missing force: thin C1/1.5 > .3 and opaque < .1: %.1f %% | thin > .3: %.1f %% | opaque > .3: %.1f %% | w > 0: %.1f %%'%(p((N(c1)>.3)&(O(c1)<.1)),p(N(c1)>.3),p(O(c1)>.3),p(O(w1p)>0))); print('  opened by (thin cell, share of the missing force): eps C1/1.5 > .3 and |H\'|/J < .3: %.1f %% | |H\'|/J > .3: %.1f %% | neither: %.1f %%'%(p((N(gc)>.3)&(N(hj)<.3)),p(N(hj)>=.3),p((N(gc)<=.3)&(N(hj)<.3))))
print('-- cells that make the miss: w > 0 at the face, thin |H\'|/J < .3')
for lo,hi in((30,1e3),(.01,30)):
    s=f&(T[...,:-1]>lo)&(T[...,:-1]<=hi)&(w1p[...,:-1]>0)&(hj[...,1:]<.3); s[...,0]=False; N=lambda z:z[...,1:][s]; x=miss[...,:-1][s]; b=np.abs(N(S/J)-1)/1.5; print(f'  depth {lo:g}-{hi:g} cells {s.sum()} missing {100*x.sum()/force[...,:-1][s].sum():+.1f} % | thin: C1/1.5',q(N(c1)),'| S/J',q(N(S/J)),'| |S/J - 1|/1.5',q(b),'| J/E',q(N(J/E)),'| |H\'|/J',q(N(hj)),'| share of the miss with |S/J-1|/1.5 > .3: %.1f %%'%(100*x[b>.3].sum()/x.sum()),'| w',q(w1p[...,:-1][s]))
