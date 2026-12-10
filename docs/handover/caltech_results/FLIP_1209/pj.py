# 09fc 1+2, 09fd: m35mms jump cells from the probe runs (every field, every cycle, double)
import glob,sys,argparse,contextlib,io,numpy as np; sys.path.insert(0,'/resnick/scratch/jingze/cand4_1209/cpu'); V='/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'; sys.path.insert(0,V); import vett,lat_chi as L
W='/resnick/scratch/jingze/cand4_1209/runs/'; c0=157890; a=sys.argv[1]; J={'old':((128,127,259),5),'new':((152,79,261),4)}[a]; T_='/resnick/groups/carnegie_poc/jingze/fresh_prod_1120/tables/rosseland_mesakap_gs98_x0.70_z0.02.txt'; D=W+f'pj_{a}/bin/m35mms.'
F={v:{} for v in('hydro_w','vet','vet_vet','vet_face')}
for v in F:
    for f in sorted(glob.glob(D+v+'.0*.bin')):
        h=open(f,'rb').read(400).decode('latin1'); import re; F[v].setdefault(int(re.findall(r'cycle=?\s*=?\s*(\d+)',h)[0])-c0,f)
with contextlib.redirect_stdout(io.StringIO()): h,deck,tab,rf,_,tu,du,ku,gm1=L.load(argparse.Namespace(dump=F['hydro_w'][1],vett=V,grid=None,table=T_))
arad=float(deck['rad_vet']['arad']); dr=np.diff(rf); me=deck['mesh']; (K0,J0,I0),n0=J; b=np.ix_(np.arange(K0-4,K0+5)%256,np.arange(J0-4,J0+5)%256,np.arange(I0-4,I0+5)); blk={'n':np.arange(n0-2,n0+2),'center_kji':np.array(J[0]),'r_faces':rf[I0-4:I0+6]}
R={v:(lambda n,v=v:vett.read_bin(F[v][n])) for v in F}
for v in F:
    for n in range(n0-2,n0+2):
        if n in F[v]:
            x=R[v](n)
            for k in x:
                if hasattr(x[k],'shape') and np.ndim(x[k])==3: blk.setdefault(f'{k}',[]).append(x[k][b])
for k in list(blk): blk[k]=np.array(blk[k])
blk['T_K']=gm1*blk['eint']/blk['dens']*tu; np.savez_compressed(f'jump_{a}.npz',**blk); print('##',a,'block',J,{k:v.shape for k,v in blk.items() if v.ndim==4 and k in('vet_e','vet_w1p','vet_fx1','vet_d11')})
q=lambda k:blk[k][:,4,4,4]; print('  cell: n',blk['n'].tolist(),'E',np.round(q('vet_e')/q('vet_e')[0],4).tolist(),'T_K',np.round(q('T_K'),0).tolist(),'J/E',np.round(q('vet_jr')/q('vet_e'),3).tolist(),'C1/1.5',np.round(q('vet_c1')/1.5,3).tolist(),"|H'|/J",np.round(q('vet_u1'),3).tolist())
for f,(dk,dj,di),nm in(('w1m',(0,0,-1),'r-'),('w1p',(0,0,1),'r+'),('w2m',(0,-1,0),'th-'),('w2p',(0,1,0),'th+'),('w3m',(-1,0,0),'ph-'),('w3p',(1,0,0),'ph+')):
    g=lambda k:blk[k][:,4+dk,4+dj,4+di]; print(f'   face {nm}: w',np.round(q('vet_'+f),4).tolist(),'| neighbour E/E(cell,first)',np.round(g('vet_e')/q('vet_e')[0],4).tolist(),'T',np.round(g('T_K'),0).tolist(),'C1/1.5',np.round(g('vet_c1')/1.5,3).tolist(),"|H'|/J",np.round(g('vet_u1'),3).tolist(),'chi dr',np.round(g('vet_chi')*dr[I0+di],3).tolist())
print('   own chi dr',np.round(q('vet_chi')*dr[I0],3).tolist())
# list test
Ls=[tuple(int(z[k]) for k in(3,5,7,9)) for z in(l.split() for l in open('fliplist_m35.txt')) if z[1]==a]; by={}
for n,i,j,k in Ls: by.setdefault(n,[]).append((k,j,i))
rng=np.random.default_rng(1); hit=tot=rh=rt=0; W6=['vet_w1m','vet_w1p','vet_w2m','vet_w2p','vet_w3m','vet_w3p']; prev=None; H={}; S={}
for n in range(1,13):
    x=R['vet'](n); w=np.stack([x[k] for k in W6]); hy=R['hydro_w'](n); H[n]=dict(T=gm1*hy['eint']/hy['dens']*tu,v=np.stack([hy[k] for k in('velx','vely','velz')]),E=x['vet_e'])
    if prev is not None and n in by:
        dw=np.abs(w-prev).max(0); P=np.array(by[n]).T; hit+=(dw[tuple(P)]>.005).sum(); tot+=P.shape[1]; m=20; kk,jj=rng.integers(0,256,(2,P.shape[1]*m)); rh+=(dw[kk,jj,np.repeat(P[2],m)]>.005).sum(); rt+=P.shape[1]*m
    prev=w
print(f'  list |s| > .05: cells with a change of w > .005 on some face in that cycle: {hit} of {tot} ({hit/tot:.3f}); random cells of the same shells {rh/rt:.3f}')
# gas response: one-cycle outliers of E > 5 %
rT=[];lT=[];rv=[];lv=[];nT=[];nv=[]; cnt=0
for n in range(3,11):
    E=H[n]['E']/(.5*(H[n-1]['E']+H[n+1]['E']))-1; E-=np.median(E.reshape(-1,E.shape[-1]),0); P=np.where(np.abs(E)>.05); cnt+=len(P[0])
    if not len(P[0]): continue
    T={m:H[m]['T'][P] for m in(n-1,n,n+2)}; v={m:H[m]['v'][(slice(None),)+P] for m in(n-1,n,n+2)}; i=P[2]; lnT=np.log(H[n]['T']/H[n-1]['T']); sT=lnT.reshape(-1,lnT.shape[-1]).std(0)[i]; dv=np.sqrt(((H[n]['v']-H[n-1]['v'])**2).sum(0)); sv=np.sqrt((dv**2).reshape(-1,dv.shape[-1]).mean(0))[i]
    rT+=list(np.abs(np.log(T[n]/T[n-1])));lT+=list(np.abs(np.log(T[n+2]/T[n-1])));nT+=list(sT); rv+=list(np.sqrt(((v[n]-v[n-1])**2).sum(0)));lv+=list(np.sqrt(((v[n+2]-v[n-1])**2).sum(0)));nv+=list(sv)
p=lambda z:'%.2e / %.2e / %.2e'%tuple(np.percentile(z,(50,90,100))); print(f'  gas at {cnt} one-cycle outliers of E > 5 % (median / 90 % / max): |dlnT| over the jump {p(rT)}; left 2 cycles later {p(lT)}; shell rms per cycle {p(nT)}'); print(f'     |dv| (cm/s) over the jump {p(rv)}; left 2 cycles later {p(lv)}; shell rms per cycle {p(nv)}; ratio jump/rms dT {p(np.array(rT)/nT)}, dv {p(np.array(rv)/nv)}')
