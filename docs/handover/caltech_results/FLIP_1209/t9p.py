# 09fg + 09fi: the 21 largest period-2 cells of t9l62 in the probe run
import glob,sys,argparse,contextlib,io,numpy as np; sys.path.insert(0,'/resnick/scratch/jingze/cand4_1209/cpu'); V='/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'; sys.path.insert(0,V); import vett,lat_chi as L
W='/resnick/scratch/jingze/cand4_1209/runs/'; c0=32053; T_='/resnick/groups/carnegie_poc/jingze/fresh_prod_1120/tables/rosseland_mesakap_gs98_x0.70_z0.02.txt'
E={int((x:=vett.read_bin(f))['cycle'])-c0:x['vet_e'] for f in sorted(glob.glob(W+'fl_t9_new/bin/*.vet.*.bin'))}; s=sum((-1)**n*np.log(E[n]/E[n-1]) for n in range(5,13))/8; s-=np.median(s.reshape(-1,s.shape[-1]),0); o=np.argsort(np.abs(s).ravel())[::-1][:21]; C=[tuple(int(q) for q in np.unravel_index(i,s.shape)) for i in o]; nflip=int((np.abs(s)>.05).sum()); flip=np.abs(s)>.05
Hf,Vf=sorted(glob.glob(W+'t9p/bin/*hydro_w*.bin')),sorted(glob.glob(W+'t9p/bin/*.vet.*.bin')); sh=s.shape; N3,N2,N1=sh; del E
D=[(0,0,0),(0,0,1),(0,0,-1),(0,1,0),(0,-1,0),(1,0,0),(-1,0,0)]; P=np.array([[((k+a)%N3,(j+b)%N2,min(max(i+c,0),N1-1)) for a,b,c in D] for k,j,i in C]); idx=tuple(P[...,q] for q in range(3)); out={}; cyc=[]
with contextlib.redirect_stdout(io.StringIO()): h,deck,tab,rf,_,tu,du,ku,gm1=L.load(argparse.Namespace(dump=Hf[0],vett=V,grid=None,table=T_))
me=deck['mesh']; arad=float(deck['rad_vet']['arad']); c=float(deck['rad_vet']['c_light']); dr=np.diff(rf); rc=.5*(rf[1:]+rf[:-1]); dth=(float(me['x2max'])-float(me['x2min']))/N2; dph=(float(me['x3max'])-float(me['x3min']))/N3; th=float(me['x2min'])+(np.arange(N2)+.5)*dth
for hf,vf in zip(Hf,Vf):
    h,x=vett.read_bin(hf),vett.read_bin(vf); assert h['cycle']==x['cycle']; cyc.append(int(h['cycle'])-c0)
    for k in('dens','velx','vely','velz','eint'): out.setdefault(k,[]).append(h[k][idx].astype(float))
    for k in x:
        if k.startswith('vet_'): out.setdefault(k,[]).append(x[k][idx].astype(float))
A={k:np.array(v) for k,v in out.items()}; A['cycle']=np.array(cyc); A['cells_kji']=P; A['T_K']=gm1*A['eint']/A['dens']*tu; A['B']=arad*(gm1*A['eint']/A['dens'])**4; ep=np.minimum(A['vet_kpc'],1); A['S']=ep*A['B']+(1-ep)*A['vet_jr']; A['kappa_R']=A['vet_chi']/A['dens']; A['kappa_P']=A['vet_kpc']*A['vet_chi']/A['dens']
A['tau_r']=A['vet_chi']*dr[idx[2]]; A['tau_th']=A['vet_chi']*rc[idx[2]]*dth; A['tau_ph']=A['vet_chi']*rc[idx[2]]*np.sin(th[idx[1]])*dph; np.savez_compressed('t9p_cells.npz',**A); n=np.array(cyc); print('cycles after the restart',cyc,'| cells flipping with period 2 by > 5 % (12-cycle run, all cells):',nflip)
alt=lambda q:abs(np.mean([(-1)**n[m]*(q[m]-q[m-1]) for m in range(1,len(n)) if n[m]>=3]))   # mean alternating step
nw=nk=0
for a,cell in enumerate(C):
    f='w1m w1p w2m w2p w3m w3p'.split(); wa=[alt(A['vet_'+q][:,a,0]) for q in f]; b=int(np.argmax(wa)); nbr={0:2,1:1,2:4,3:3,4:6,5:5}[b]; e=A['vet_e'][:,a,0]; w=A['vet_'+f[b]][:,a,0]; tn=['tau_r','tau_r','tau_th','tau_th','tau_ph','tau_ph'][b]; r=[(e[m]-e[m-1])*(w[m]-w[m-1]) for m in range(1,len(n)) if n[m]>=3]; dk=[alt(np.log(A[q][:,a,0])) for q in('kappa_R','kappa_P')]; ok=wa[b]>.005; nw+=ok; nk+=min(dk)>=.1
    print(f"{cell} s {s[cell]:+.2f} | E {' '.join('%.3f'%q for q in e/e[0])} | T {' '.join('%.0f'%q for q in A['T_K'][:,a,0])} | face {f[b]} w {' '.join('%.4f'%q for q in w)} alt {wa[b]:.4f} {'YES' if ok else 'no'} | w high when E falls: {sum(q<0 for q in r)}/{len(r)} | depth cell {A[tn][-1,a,0]:.3g} neighbour {A[tn][-1,a,nbr]:.3g} | thin C1/1.5 {' '.join('%.3f'%q for q in A['vet_c1'][:,a,nbr]/1.5)} |H'|/J {' '.join('%.3f'%q for q in A['vet_u1'][:,a,nbr])} | own C1/1.5 {' '.join('%.3f'%q for q in A['vet_c1'][:,a,0]/1.5)} | kappa_R alt {dk[0]:.3f} kappa_P alt {dk[1]:.3f}")
print('cells with a face w alternating by > .005:',nw,'of 21; kappa_R and kappa_P alternating by >= 10 %:',nk,'of 21')
np.save('t9flip_mask.npy',np.array(np.where(flip)))
