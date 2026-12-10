import sys,glob,argparse,contextlib,io,numpy as np; V='/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'; sys.path[:0]=[V,'.']; import vett,lat_chi as L
for a in('v_2','v_t'):
    hp=sorted(glob.glob(f'../runs/{a}/bin/*.hydro_w.*.bin'))[-1]
    with contextlib.redirect_stdout(io.StringIO()): h,deck,tab,rf,_,tu,du,ku,gm1=L.load(argparse.Namespace(dump=hp,vett=V,grid=None,table=sys.argv[1]))
    x=vett.read_bin(sorted(glob.glob(f'../runs/{a}/bin/*.vet.0*.bin'))[-1]); assert x['cycle']==h['cycle']; d=h['dens'].astype(float); t=d*ku*L.kappa(tab,gm1*h['eint']/d*tu,d*du)*np.diff(rf); E=x['vet_e'].astype(float); m=np.full(E.shape,np.inf)
    for ax in(0,1):
        for s in(1,-1): m=np.minimum(m,np.roll(E,s,ax))
    m[...,1:]=np.minimum(m[...,1:],E[...,:-1]); m[...,:-1]=np.minimum(m[...,:-1],E[...,1:]); b=(t>=10)&(E<m); b[...,[0,-1]]=False; c=np.argwhere(b); r=E/m
    print(a,'cycle',h['cycle'],'opaque cells (chi dr >= 10) with E below all six neighbours:',len(c),'| by more than 1 %:',int((b&(r<.99)).sum()),'10 %:',int((b&(r<.9)).sum()),'2x:',int((b&(r<.5)).sum()),'| shells < 160:',int(b[...,:160].sum()))
    for q in sorted(map(tuple,c),key=lambda q:r[q])[:40]: print('   k j i',*[int(v) for v in q],'E/lowest neighbour %.3f chi dr %.1f'%(r[q],t[q]))
