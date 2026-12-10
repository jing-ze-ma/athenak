import sys,glob,re,argparse,contextlib,io,numpy as np; sys.path[:0]=['/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean','.']; import vett,lat_chi as L
T_='/resnick/groups/carnegie_poc/jingze/fresh_prod_1120/tables/rosseland_mesakap_gs98_x0.70_z0.02.txt'; V='/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'; S=(slice(171,179),slice(28,37),slice(143,156)); cy=lambda p:int(re.search(rb'cycle=\s*(\d+)',open(p,'rb').read(4096))[1])
def state(hp,vp,tag,o):
    with contextlib.redirect_stdout(io.StringIO()): h,deck,tab,rf,_,tu,du,ku,gm1=L.load(argparse.Namespace(dump=hp,vett=V,grid=None,table=T_))
    d=h['dens'].astype(float); T=gm1*h['eint']/d*tu; k=ku*L.kappa(tab,T,d*du); o[tag+'_cycle']=h['cycle']; o[tag+'_kappa']=k[S]; o[tag+'_T']=T[S]; o[tag+'_chidr']=(d*k*np.diff(rf))[S]; o['x1f']=np.asarray(rf)[143:157]
    for q,x in((h,'hydro_w'),(vett.read_bin(vp),'vet')):
        assert q['cycle']==h['cycle']
        for n,v in q.items():
            if isinstance(v,np.ndarray) and v.ndim==3: o[f'{tag}_{n}']=v[S]
B='/resnick/scratch/jingze/cand4_1209/runs/t9fin6/bin/'; last=lambda g:max(glob.glob(g),key=cy)
for a in('sw1','sw2'):
    f=sorted(((cy(p)-32253,p) for p in glob.glob(f'runs/{a}/bin/*.vet_e.*.bin'))); f=dict(f); n=sorted(f); o={'cycles':np.array(n),'k':np.arange(171,179),'j':np.arange(28,37),'i':np.arange(143,156),'E':np.array([vett.read_bin(f[c])['vet_e'][S] for c in n])}
    state(last(B+'*.hydro_w.*.bin'),last(B+'*.vet.0*.bin'),'first',o); state(last(f'runs/{a}/bin/*.hydro_w.*.bin'),last(f'runs/{a}/bin/*.vet.0*.bin'),'last',o); np.savez_compressed(f'corner_{a}.npz',**o); print(a,'cycles',n[0],'-',n[-1],'first',o['first_cycle'],'last',o['last_cycle'],sorted(k for k in o if k.startswith('last')),o['E'].shape)
