import sys,glob,re,numpy as np
sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
W='/resnick/scratch/jingze/cand_1209/runs/'; aR=7.5657e-15; MK=0.62*1.66053907e-24/1.380649e-16; Rs=6.957e10
g=np.array([l.split()[:4] for l in open(W+'bsg400_hydro/bsg3d.x1grid.txt') if not l.startswith('#') and len(l.split())==4],float); hd=open(sorted(glob.glob(W+'bsg400_hydro/bin/*hydro_w*.bin'))[0],'rb').read(90000).decode('latin1'); gm=[float(l.split('=')[1].split('#')[0]) for l in hd.split('\n') if l.split('=')[0].strip()=='star_gm']
n1=256; ng=(len(g)-n1)//2; rf=g[ng:ng+n1+1,1]; rc=g[ng:ng+n1,2]; dr=np.diff(rf); t1,t2,dp=np.pi/3,2*np.pi/3,np.pi/3
def load(a,n): return vett.read_bin(f'{W}bsg400_{a}/bin/bsg3d.hydro_w.{n:05d}.bin')
def prof(x):
    K=np.zeros((3,n1)); rho=np.zeros(n1); T=np.zeros(n1); S=[]; vr=np.zeros(n1); nt=np.zeros(n1)
    for q in x['_rows']:
        n3,n2,m=q['dens'].shape; i=slice(q['i0'],q['i0']+m); th=np.linspace(t1,t2,n2+1); w=(np.cos(th[:-1])-np.cos(th[1:]))[None,:,None]*dp/n3; vol=w*(rf[1:]**3-rf[:-1]**3)[i]/3; R=q['dens']; om=w.sum()*n3
        for k,v in enumerate(('velx','vely','velz')): K[k,i]=(0.5*R*q[v]**2*vol).sum((0,1))
        rho[i]=(R*w).sum((0,1))/om; T[i]=(2/3*q['eint']*MK*w).sum((0,1))/om/rho[i]; v=q['velx']-(q['velx']*w).sum((0,1))/om; vr[i]=np.sqrt((v**2*w).sum((0,1))/om)
        F=np.abs(np.fft.fft2(v,axes=(0,1)))**2; kk=np.hypot(np.abs(np.fft.fftfreq(n3))[:,None],np.abs(np.fft.fftfreq(n2))[None,:]); an=np.degrees(np.arctan2(*np.broadcast_arrays(np.abs(np.fft.fftfreq(n2))[None,:],np.abs(np.fft.fftfreq(n3))[:,None]))); an=np.minimum(an,90-an); tot=F.sum((0,1))+1e-300
        b=[(kk>1/4),(kk>1/8)&(kk<=1/4),(kk>1/16)&(kk<=1/8),(kk>1/32)&(kk<=1/16),(kk>0)&(kk<=1/32)]; s=[F[z].sum(0)/tot for z in b]+[F[(kk>0)&(kk<=1/4)&(an<15)].sum(0)/(F[(kk>0)&(kk<=1/4)].sum(0)+1e-300)]; S.append(np.array(s)); nt[i]=q['f']
    Pg=rho*T/MK; Pr=aR*T**4/3; P=Pg+Pr; be=Pg/P; G1=be+(4-3*be)**2*(2/3)/(be+12*(2/3)*(1-be)); d=lambda y:np.gradient(np.log(y),rc); N2=gm[0]/rc**2*(d(P)/G1-d(rho)) if gm else np.nan*rc; return K,rho,T,np.concatenate(S,1),vr,N2,nt
if __name__=='__main__':
    print('star_gm',gm,'ng',ng,'lateral factor changes at cells',[ (int(i),f'{rf[i]/Rs:.2f} Rsun') for i in np.where(np.diff(prof(load("mean",0))[6])!=0)[0]+1],'dr steps at',[(int(i),f'{rf[i]/Rs:.2f} Rsun',f'{dr[i]/dr[i-1]:.2f}') for i in range(1,n1) if abs(dr[i]/dr[i-1]-1)>.2])
    for n in [int(z) for z in sys.argv[1:]]:
        a,b=load('mean',n),load('hydro',n); A,B=prof(a),prof(b); ex=(B[0]-A[0]).sum(0); tot=ex.sum(); N2=A[5]; N2b=B[5]
        print(f"\n## dump {n} cycle {a['cycle']}/{b['cycle']} t {a['time']:.0f}/{b['time']:.0f} KE mean {A[0].sum():.3e} hydro {B[0].sum():.3e} excess {tot:.3e} | share of excess with N2<0 (mean state of mean / hydro arm) {ex[N2<0].sum()/tot:.3f} {ex[N2b<0].sum()/tot:.3f}")
        print('r/Rsun f | KE mean hydro excess% | v_r rms mean hydro | N2 | hydro: <4 4-8 8-16 16-32 >32 cells, aligned | mean: same')
        for lo in range(0,n1,8):
            s=slice(lo,lo+8); f=lambda X:' '.join(f'{z:.2f}' for z in (X[3][:,s]*X[4][s]**2).sum(1)/(X[4][s]**2).sum()); print(f"{rf[lo]/Rs:.1f}-{rf[min(lo+8,n1)]/Rs:.1f} {int(A[6][lo])} | {A[0][:,s].sum():.2e} {B[0][:,s].sum():.2e} {100*ex[s].sum()/tot:.1f} | {A[4][s].mean():.2e} {B[4][s].mean():.2e} | {N2[s].mean():+.1e} | {f(B)} | {f(A)}")
