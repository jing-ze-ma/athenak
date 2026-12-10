# 09fl + 09fm: study-stop arms. control s1 bitwise; jumps; differences against arm 2 (1e-9) at cycles 1, 4, 12; cost
import glob,re,sys,argparse,contextlib,io,numpy as np; sys.path.insert(0,'/resnick/scratch/jingze/cand4_1209/cpu'); V='/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'; sys.path.insert(0,V); import vett,lat_chi as L
W='/resnick/scratch/jingze/cand4_1209/runs/'; c0=157890; T_='/resnick/groups/carnegie_poc/jingze/fresh_prod_1120/tables/rosseland_mesakap_gs98_x0.70_z0.02.txt'; G=6.6743e-8
def ix(a,v): return {int(re.findall(r'cycle=?\s*=?\s*(\d+)',open(f,'rb').read(400).decode('latin1'))[0])-c0:f for f in sorted(glob.glob(f'{W}fl_m35_{a}/bin/*.{v}.0*.bin'))}
x=sys.argv[1]; E0=ix(x,'vet'); E1=ix(x+'s1','vet'); print('##',x,'CONTROL arm 1 bitwise against c77:',[bool(np.array_equal(vett.read_bin(E0[n])['vet_e'],vett.read_bin(E1[n])['vet_e'])) for n in range(1,13)],flush=True)
for s in('s1','s2','s3','s4'):
    F=ix(x+s,'vet'); 
    if len(F)<12: print(s,'missing'); continue
    E={n:vett.read_bin(F[n])['vet_e'] for n in F}; c=np.zeros(3,int); mx=[]
    for m in range(5,13):
        y=[E[q]/E[q-1]-1 for q in(m-2,m-1,m)]; z=.25*(y[2]-2*y[1]+y[0]); z-=np.median(z.reshape(-1,z.shape[-1]),0); z=np.abs(z); c+=[(z>t).sum() for t in(1e-3,1e-2,5e-2)]; mx.append(z.max())
    t=open(f'{W}fl_m35_{x}{s}/log',errors='replace').read(); C=re.findall(r'^CLEAN cycle (\d+) t2s (\d+) it (\d+) \(sum (\d+)\).* solves (\d+)',t,re.M); e=[float(q) for q in re.findall(r'^elapsed=(\S+) cycle',t,re.M)]; w=[e[i+1]-e[i] for i in range(1,len(e)-2)]; cs=re.findall(r'clean stage steps (\S+)',t); sw=[q for q in re.findall(r'CLEAN WARNING.*',t) if 'output3/id' not in q]
    print(f"{s}: |s| > 1e-3, 1e-2, 5e-2: {c.tolist()} largest {' '.join('%.3g'%q for q in mx)} | solver warnings {len(sw)} DT_RETRY {len(re.findall('^DT_RETRY',t,re.M))} failed {len(re.findall(r'stage solve failed|not converged',t))} | passes(solves)/stage {sum(int(q[4]) for q in C)/len(C):.3f} iterations/stage {sum(int(q[3]) for q in C)/len(C):.2f} | s/cycle with dumps median {np.median(w):.3f} | stage-step wall, 12 cycles {cs[-1] if cs else None} s | env {sorted(set(re.findall(r'ENVWRAP rank (.*)',t)))}",flush=True)
with contextlib.redirect_stdout(io.StringIO()): h,deck,tab,rf,_,tu,du,ku,gm1=L.load(argparse.Namespace(dump=ix(x+'s2','hydro_w')[1],vett=V,grid=None,table=T_))
c=float(deck['rad_vet']['c_light']); gm=float(deck['problem'].get('star_gm',0) or 0); r=.5*(rf[1:]+rf[:-1]); g=gm/r**2
for n in(1,4,12):
    H2,V2=vett.read_bin(ix(x+'s2','hydro_w')[n]),vett.read_bin(ix(x+'s2','vet')[n]); d=H2['dens']; cs=np.sqrt(5/3*gm1*H2['eint']/d); chi=d*ku*L.kappa(tab,gm1*H2['eint']/d*tu,d*du); wt=chi/(c*d*g)
    for s in('s1','s3','s4'):
        if 12 not in ix(x+s,'vet'): continue
        H,Q=vett.read_bin(ix(x+s,'hydro_w')[n]),vett.read_bin(ix(x+s,'vet')[n]); o={}
        for k,v in(('v_r','velx'),('v_th','vely'),('v_ph','velz')): o['d'+k+'/cs']=np.abs(H[v]-H2[v])/cs
        o['de/e']=np.abs(H['eint']/H2['eint']-1); o['dE/E']=np.abs(Q['vet_e']/V2['vet_e']-1)
        for k in('1','2','3'): o['dF'+k+' chi/(c rho g)']=np.abs(Q['vet_f'+k]-V2['vet_f'+k])*wt
        print(f'n {n} {s} against s2, largest | 99.9 %:','; '.join(f'{k} {v.max():.2e} | {np.partition(v.ravel(),-v.size//1000)[-v.size//1000]:.2e}' for k,v in o.items()),flush=True)
