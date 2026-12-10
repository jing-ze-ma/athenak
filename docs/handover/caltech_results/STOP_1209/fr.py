import glob,re,sys,numpy as np; sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
W='/resnick/scratch/jingze/cand4_1209/runs/'; c0=157890
def ix(a,v='vet'): return {int(re.findall(r'cycle=?\s*=?\s*(\d+)',open(f,'rb').read(400).decode('latin1'))[0])-c0:f for f in sorted(glob.glob(f'{W}fl_m35_{a}/bin/*.{v}.0*.bin'))}
a,b=vett.read_bin(ix('frdc')[1]),vett.read_bin(ix('news1')[1]); h,g=vett.read_bin(ix('frdc','hydro_w')[1]),vett.read_bin(ix('news1','hydro_w')[1]); print('CONTROL PF_RW unset, cycle 1, bitwise: vet',all(np.array_equal(a[k],b[k]) for k in b if k.startswith('vet_')),'hydro_w',all(np.array_equal(h[k],g[k]) for k in('dens','velx','vely','velz','eint')))
for s in sys.argv[1:]:
    F=ix(s)
    if len(F)<12: print(s,'only',len(F)); continue
    E={n:vett.read_bin(F[n])['vet_e'] for n in F}; c=np.zeros(3,int); mx=[]
    for m in range(5,13):
        y=[E[q]/E[q-1]-1 for q in(m-2,m-1,m)]; z=.25*(y[2]-2*y[1]+y[0]); z-=np.median(z.reshape(-1,z.shape[-1]),0); z=np.abs(z); c+=[(z>t).sum() for t in(1e-3,1e-2,5e-2)]; mx.append(z.max())
    t=open(f'{W}fl_m35_{s}/log',errors='replace').read(); C=re.findall(r'^CLEAN cycle (\d+) t2s (\d+) it (\d+) \(sum (\d+)\).* solves (\d+)',t,re.M); sw=[q for q in re.findall(r'CLEAN WARNING.*',t) if 'output3/id' not in q]; cs=re.findall(r'clean stage steps (\S+)',t)
    print(f"{s}: |s| > 1e-3, 1e-2, 5e-2: {c.tolist()} largest {' '.join('%.3g'%q for q in mx)} | warnings {len(sw)} DT_RETRY {len(re.findall('^DT_RETRY',t,re.M))} | solves/stage {sum(int(q[4]) for q in C)/len(C):.3f} it/stage {sum(int(q[3]) for q in C)/len(C):.2f} | stage wall {cs[-1] if cs else None} | env {sorted(set(re.findall(r'ENVWRAP rank (.*)',t)))}",flush=True)
