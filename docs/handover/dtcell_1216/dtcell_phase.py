#!/usr/bin/env python3
"""Which cells set the hydro step of a star dump (read-only).
python3 dtcell.py REPO DUMP.hydro_w.XXXXX.bin [DUMP.vet.XXXXX.bin] [cfl=0.3 floorC=0.6 rhofl=1e-14 merge_rmax=0 merge_f=2 gamma=1.6667 phi=0]
The code's rule (hydro_newdt.cpp): dense gas cfl*h_d/(|v_d|+c_d), smallest direction; gas with rho < rhofl: floorC/sum_d((|v_d|+c_d)/h_d).
c^2 = gamma p/rho + 4/9 E/rho (1-exp(-tau_d)) (D = 1/3; opacity 0.35 cm2/g or the one given).  Widths: dr, r dtheta, r sin(theta) dphi."""
import sys,os,numpy as np
repo=sys.argv[1]; sys.path.insert(0,repo+'/vis/python'); import bin_convert as bc
a=[x for x in sys.argv[2:] if '=' not in x]; o=dict(cfl=.3,floorC=.6,rhofl=1e-14,merge_rmax=0.,merge_f=2.,gamma=5/3.,kap=.35); o.update({k:float(v) for k,v in (x.split('=') for x in sys.argv[2:] if '=' in x)})
h=bc.read_binary(a[0]); v=bc.read_binary(a[1]) if len(a)>1 else None
D=h['mb_data']; n=h['n_mbs']; g=np.asarray(h['mb_geometry']); print(a[0],'time',h['time'],'cycle',h['cycle'],'blocks',n,'vars',h['var_names'])
hd='\n'.join(x if isinstance(x,str) else x.decode() for x in h['header'])
def key(b,k,d=None):
    on=False
    for l in hd.split('\n'):
        l=l.split('#')[0].strip()
        if l.startswith('<'): on=(l=='<%s>'%b)
        elif on and '=' in l and l.split('=')[0].strip()==k: return l.split('=',1)[1].strip()
    return d
E=v['mb_data'][[k for k in v['var_names'] if k.endswith('_e')][0]] if v else None
rows=[]; cls={}; bins=np.array([0,1.7e12,2.5e12,3.5e12,5e12,6.5e12,8e12,1e13,1.3e13,2e13,1e14]); hmin=np.full((len(bins)-1,2),1e99); hn=np.zeros((len(bins)-1,2,3)); cut=(87.,60.,45.)
alt={k:1e99 for k in ('all','no thin gas','v<=1e8','v<=3e7 thin','no thin, v<=1e8')}
for m in range(n):
    d=np.asarray(D['dens'][m],float); nk,nj,ni=d.shape; x=g[m]
    xf=np.asarray(h['mb_x1f'][m],float) if 'mb_x1f' in h else np.linspace(x[0],x[1],ni+1)
    dr=np.diff(xf); r=.5*(xf[1:]+xf[:-1])
    th=x[2]+(np.arange(nj)+.5)*(x[3]-x[2])/nj; dt_=(x[3]-x[2])/nj; dp=(x[5]-x[4])/nk
    mf=np.where(r<o['merge_rmax'],o['merge_f'],1.)
    H=[np.broadcast_to(dr,d.shape),np.broadcast_to(r*dt_*mf,d.shape),np.broadcast_to(r*np.sin(th)[:,None]*dp*mf,d.shape)]
    ei=np.asarray(D['eint'][m],float); c2=o['gamma']*(o['gamma']-1)*ei/d; V=[np.asarray(D[k][m],float) for k in ('velx','vely','velz')]; R=np.broadcast_to(r,d.shape)
    thin=d<o['rhofl']
    cr=(4/9.)*np.asarray(E[m],float)/d; ce=np.sqrt(c2+cr)   # CALTECH: the code's in-phase weight, 1-exp(-x^2), x = tau_d c_eq/c (rad_signal_speed_diff + _phase = true)
    cs=[np.sqrt(c2+cr*(1-np.exp(-(o['kap']*d*q*ce/2.99792458e10)**2))) for q in H]
    def dt(vc=1e99,vt=1e99):
        w=[np.minimum(np.abs(a_),np.where(thin,min(vc,vt),vc))+c for a_,c in zip(V,cs)]; y=[b/q for b,q in zip(w,H)]
        return np.where(thin,o['floorC']/(y[0]+y[1]+y[2]),o['cfl']/np.maximum(np.maximum(y[0],y[1]),y[2])),y
    t,y=dt(); alt['all']=min(alt['all'],t.min()); alt['no thin gas']=min(alt['no thin gas'],t[~thin].min() if (~thin).any() else 1e99)
    t8=dt(1e8)[0]; alt['v<=1e8']=min(alt['v<=1e8'],t8.min()); alt['no thin, v<=1e8']=min(alt['no thin, v<=1e8'],t8[~thin].min() if (~thin).any() else 1e99); alt['v<=3e7 thin']=min(alt['v<=3e7 thin'],dt(1e99,3e7)[0].min())
    ib=np.digitize(R,bins)-1
    for b in range(len(bins)-1):
        for c,s in ((0,~thin),(1,thin)):
            z=t[(ib==b)&s]
            if z.size: hmin[b,c]=min(hmin[b,c],z.min()); hn[b,c]+=[(z<u).sum() for u in cut]
    for q in np.argsort(t,None)[:6]:
        k,j,i=np.unravel_index(q,t.shape); rows.append((t[k,j,i],m,k,j,i,r[i],np.degrees(th[j]),d[k,j,i],V[0][k,j,i],V[1][k,j,i],V[2][k,j,i],[c[k,j,i] for c in cs],ei[k,j,i]/d[k,j,i],int(np.argmax([w[k,j,i] for w in y]))+1,E[m][k,j,i] if E is not None else 0))
rows.sort(key=lambda z:z[0]); print('the 15 cells with the smallest step (dir = direction with the largest rate)')
for z in rows[:15]: print('dt %6.1f mb %d k %d j %d i %d r %.3e theta %.1f rho %.1e v %+.1e %+.1e %+.1e c %.1e %.1e %.1e e/rho %.1e dir %d E %.1e'%(*z[:11],*z[11],z[12],z[13],z[14]))
print('r range: dense gas min dt, cells below %g/%g/%g s | thin gas (rho < %g) the same'%(*cut,o['rhofl']))
for b in range(len(bins)-1): print('%.1e-%.1e  %s %9d %9d %9d | %s %9d %9d %9d'%(bins[b],bins[b+1],'%7.1f'%hmin[b,0] if hmin[b,0]<1e90 else '      -',*hn[b,0],'%7.1f'%hmin[b,1] if hmin[b,1]<1e90 else '      -',*hn[b,1]))
print('smallest step if:',' | '.join('%s %.1f'%(k,w) for k,w in alt.items()))
