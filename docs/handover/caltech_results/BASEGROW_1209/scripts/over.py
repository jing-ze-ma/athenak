import numpy as np,glob,os
B='/resnick/scratch/jingze/basegrow_1209/red2/'
out=['# dumps written by both sides of the restart (killed run C0, resumed run C from rst 00007, cycle ~100600)','dump  t_C0  t_C  cyc_C0 cyc_C | KE_r(base,kh20-27) C0, C | vr modes kh20-27 rel. difference at r=7.09e11, 6.84e11 | rel.diff of all low modes r=8.0e11']
kp=np.r_[0:33,-32:0]; kh=np.hypot(kp[:,None],np.arange(33)[None]); q=(kh>=20)&(kh<=27)
for k in range(289,296):
    a,b=[np.load(f'{B}{t}/{k:05d}.npz') for t in('C0','C')]; V=np.diff(a['xf']**3)[:140]/3*.349*.347; K=lambda z:(abs(z['g_vr'][q])**2*z['rho'][:140]*V*.5)[:,:120].sum()*2
    d=lambda i,s:np.linalg.norm((a['g_vr']-b['g_vr'])[s][:,i])/np.linalg.norm(a['g_vr'][s][:,i])
    out.append(f"{k} {float(a['t']):.2f} {float(b['t']):.2f} {int(a['cyc'])} {int(b['cyc'])} | {K(a):.5e} {K(b):.5e} | {d(36,q):.1e} {d(10,q):.1e} | {d(125,kh>0):.1e}")
print('\n'.join(out)); open('/resnick/scratch/jingze/basegrow_1209/out/restart_overlap.txt','w').write('\n'.join(out)+'\n')
