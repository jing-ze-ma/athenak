# where are t9's cells with E > 3 J (and E > 0.1 shell median)? columns counted from the theta wall; uses orion's star_thin.py readers
import sys,types,numpy as np
sys.modules.setdefault('h5py',types.ModuleType('h5py')); import star_thin as S, bin_convert as bc
P='/resnick/scratch/jingze/prod2_1214/runs/t9l62/run/'; B=bc.read_binary(P+'bin/t9l62.vet.00051.bin'); geo=np.asarray(B['mb_geometry']); t0=np.unique(np.round(geo[:,2],9)); p0=np.unique(np.round(geo[:,4],9))
old={}
for f in('00007','00008'):
    s=S.setup(P+'rst/t9l62.%s.rst'%f); g=s.g; nk,nj,ni=[n-2*g for n in s.n]; print('=====',f,'time',s.time,'blocks',s.nmb,'theta cells',nj*len(t0),'phi cells',nk*len(p0))
    SH=(0,4,20,24,40,60,90,120); E={l:np.zeros((nk*len(p0),nj*len(t0))) for l in SH}; J={l:np.zeros((nk*len(p0),nj*len(t0))) for l in SH}
    for m in range(s.nmb):
        a=int(np.argmin(abs(p0-geo[m,4])));b=int(np.argmin(abs(t0-geo[m,2]))); e=s.ch(m,s.m0-1); j=s.ch(m,s.q0+s.nq+22)
        for l in SH: i=g+ni-1-l; E[l][a*nk:(a+1)*nk,b*nj:(b+1)*nj]=e[g:-g,g:-g,i]; J[l][a*nk:(a+1)*nk,b*nj:(b+1)*nj]=j[g:-g,g:-g,i]
    xf=np.asarray(B['mb_x1f'][0]) if 'mb_x1f' in B else None; nt=nj*len(t0)
    for l in SH:
        e,j=E[l],J[l]; md=np.median(e); r=e/j; hot=r>3; hb=hot&(e>.1*md); d=np.abs(e-j); c=hb.sum(0); ed=np.minimum(np.arange(nt),nt-1-np.arange(nt))
        print('shell %3d below the top, r %.3e: E>3J and bright %5d | in theta columns 0,1,2,3-5,6-12 from a wall: %s | farther in %d | per wall (low, high theta) %d %d | dark hot cells %d, of them within 3 columns of a wall %d'%(l+1,.5*(xf[ni-1-l]+xf[ni-l]) if xf is not None else 0,hb.sum(),' '.join(str(int(c[(ed>=u)&(ed<=v)].sum())) for u,v in((0,0),(1,1),(2,2),(3,5),(6,12))),c[ed>12].sum(),c[:13].sum(),c[-13:].sum(),(hot&~hb).sum(),(hot&~hb)[:,ed<3].sum()))
        pm=lambda x:' '.join('%.2f'%v for v in x)
        print('        phi mean of E / shell median, columns 0-7 low: %s | high: %s | inside %.2f ; median E/J col 0-5 low %s high %s inside %.2f'%(pm(e.mean(0)[:8]/md),pm(e.mean(0)[::-1][:8]/md),e[:,ed>20].mean()/md,pm(np.median(r,0)[:6]),pm(np.median(r,0)[::-1][:6]),np.median(r[:,ed>20])))
        ep=np.minimum(np.arange(e.shape[0]),e.shape[0]-1-np.arange(e.shape[0])); print('        phi walls: bright hot cells in phi columns 0-2: %d of them outside the theta edge (3 columns): %d'%(hb[ep<3].sum(),(hb&(ed>=3)[None,:]&(ep<3)[:,None]).sum()),'| share of sum|E-J| in theta columns 0-2: %.3f'%(d[:,ed<3].sum()/d.sum()))
print('END')
