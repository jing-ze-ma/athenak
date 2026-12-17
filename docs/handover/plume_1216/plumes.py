# 09i291 items 3 and 4 (read-only): fast dense outflow of the old t9, and the slice round the unconverged cell
import os,sys,numpy as np
F='/resnick/groups/carnegie_poc/jingze/fresh_prod_1120/tables/'; R='/resnick/scratch/jingze/prod2_1214/runs/t9l62/run'
os.environ.update(ANA_OPAC=F+'rosseland_mesakap_gs98_x0.70_z0.02.txt',ANA_BASE='t9l62',ANA_MU='0.674',ANA_DFLOOR='3.6e-19',ANA_RSLAB='1e99',ANA_RFLX='1e98',ANA_RANCH='1')
sys.path.insert(0,'/resnick/scratch/jingze/consist_1215'); sys.path.insert(0,'/resnick/scratch/jingze/dbg_1216/src_9713fd742_F/vis/python')
import glob
lg=sorted(glob.glob(R+'/log*'))[0]; D0='/resnick/scratch/jingze/plume_1216/in'; os.makedirs(D0,exist_ok=True)
for a,b in ((lg,'log'),(sorted(glob.glob(R+'/*x1grid.txt')+glob.glob(R+'/../*x1grid.txt'))[0],'t9l62.x1grid.txt')):
    if not os.path.lexists(D0+'/'+b): os.symlink(a,D0+'/'+b)
sys.argv=['a',D0]; import ana
import bin_convert as bc
def label(q):
    """26-connected regions, phi and theta periodic: label of each True cell (numpy only)"""
    n3,n2,n1=q.shape; k,j,i=np.nonzero(q); key=(k.astype(np.int64)*n2+j)*n1+i; N=key.size; lab=np.arange(N); E=[]
    for a in(-1,0,1):
        for b in(-1,0,1):
            for c in(-1,0,1):
                if (a,b,c)<=(0,0,0): continue
                ii=i+c; ok=(ii>=0)&(ii<n1); kk=(((k+a)%n3).astype(np.int64)*n2+(j+b)%n2)*n1+np.clip(ii,0,n1-1); s=np.searchsorted(key,kk); s=np.minimum(s,N-1); h=ok&(key[s]==kk); E.append((np.nonzero(h)[0],s[h]))
    A=np.concatenate([e[0] for e in E]); B=np.concatenate([e[1] for e in E])
    while True:
        m=np.minimum(lab[A],lab[B]); new=lab.copy(); np.minimum.at(new,A,m); np.minimum.at(new,B,m); new=new[new]
        if (new==lab).all(): break
        lab=new
    u,L=np.unique(lab,return_inverse=True); out=np.zeros(q.shape,np.int32); out[k,j,i]=L+1; return out,len(u)
K=ana.Kappa(); P=ana.Kappa(F+'planck_ext2_gs98_x0.70_z0.02.txt'); GM=7.4033817458e27; C=2.99792458e10
def load(n):
    h=bc.read_binary(R+'/bin/t9l62.hydro_w.%s.bin'%n); v=bc.read_binary(R+'/bin/t9l62.vet.%s.bin'%n); g=np.asarray(h['mb_geometry']); nb=h['n_mbs']
    t0=np.unique(np.round(g[:,2],9)); p0=np.unique(np.round(g[:,4],9)); s=np.asarray(h['mb_data']['dens'][0]).shape; G={}
    def asm(d):
        o=np.empty((s[0]*len(p0),s[1]*len(t0),s[2]),np.float32)
        for m in range(nb):
            a=int(np.argmin(abs(p0-g[m,4])));b=int(np.argmin(abs(t0-g[m,2]))); o[a*s[0]:(a+1)*s[0],b*s[1]:(b+1)*s[1]]=np.asarray(d[m])
        return o
    w={k:asm(h['mb_data'][k]) for k in h['var_names']}; w.update({k:asm(v['mb_data'][k]) for k in('vet_e','vet_f1')})
    xf=np.asarray(h['mb_x1f'][0],float) if 'mb_x1f' in h else ana.faces(); return h,w,xf,g,s,t0,p0
for n in sys.argv[1:] and ('00044','00051','00047'):
    h,w,xf,g,s,t0,p0=load(n); r=.5*(xf[1:]+xf[:-1]); rho=w['dens'].astype(float); pg=(2/3.)*w['eint']; T=pg*ana.MUK/rho; kap=K(rho,T); grav=GM/r**2
    gam=kap*w['vet_f1']/(C*grav); beta=(w['vet_e']/3)/pg; vr=w['velx']; med=np.median(rho,axis=(0,1)); TH=(g[:,3].max()-g[:,2].min()); 
    rm=rho.mean((0,1)); Fm=w['vet_f1'].mean((0,1)); print('#####',n,'cycle',h['cycle'],'time',h['time'],'shape',rho.shape,'max v_r %.3e at rho>1e-11'%vr[rho>1e-11].max())
    for lab,q in (('v_r>5e7 & rho>1e-11',(vr>5e7)&(rho>1e-11)),('v_r>8e7 & rho>1e-11',(vr>8e7)&(rho>1e-11))):
        L,N=label(q); c=np.bincount(L.ravel()); c[0]=0; o=np.argsort(c)[::-1]; nz=(c>0).sum()
        print(lab,': cells',int(q.sum()),'of',q.size,'| connected regions',int(nz),'| single cells',int((c==1).sum()),'| <=8 cells',int(((c>0)&(c<=8)).sum()),'| share of the cells in the 10 largest %.3f'%(c[o[:10]].sum()/max(q.sum(),1)))
        if q.any():
            I=np.nonzero(q); ms=(rho*(r**2*np.diff(xf)))[q]
            print('   r/1e12 5-50-95 %%: %s | rho %s | Mach_gas %s | rho/shell median %s'%tuple(np.array2string(np.percentile(x,[5,50,95]),precision=3) for x in (r[I[2]]/1e12,rho[q],(vr/np.sqrt(5/3.*pg/rho))[q],(rho/med)[q])))
            print('   Gamma = kappa_R F_r/(c g) 5-50-95 %%: %s, share > 1: %.3f | P_r/P_g %s | kappa_R %s | v_r/v_esc %s'%(np.array2string(np.percentile(gam[q],[5,50,95]),precision=3),(gam[q]>1).mean(),np.array2string(np.percentile(beta[q],[5,50,95]),precision=3),np.array2string(np.percentile(kap[q],[5,50,95]),precision=3),np.array2string(np.percentile((vr/np.sqrt(2*GM/r))[q],[5,50,95]),precision=3)))
            for a in o[:6]:
                if c[a]<1: break
                m=np.nonzero(L==a); e=[len(np.unique(x)) for x in m]; z=(L==a); print('   region %d cells: extent phi %d theta %d r %d cells, r %.3e-%.3e, rho %.1e, v_r mean %.2e max %.2e, Gamma median %.2f, P_r/P_g %.1f, kappa %.2f'%(c[a],*e,r[m[2].min()],r[m[2].max()],np.median(rho[z]),vr[z].mean(),vr[z].max(),np.median(gam[z]),np.median(beta[z]),np.median(kap[z])))
    for b0,b1 in ((1.7e12,2.5e12),(2.5e12,3.0e12),(3.0e12,3.5e12),(3.5e12,5e12)):
        z=(r>=b0)&(r<b1); G=gam[...,z]; print('   all gas rho>1e-11, r %.1e-%.1e: share with Gamma>1 %.3f, median Gamma %.2f, rms v_r %.2e, mean rho %.1e'%(b0,b1,(G[rho[...,z]>1e-11]>1).mean(),np.median(G[rho[...,z]>1e-11]),np.sqrt((vr[...,z][rho[...,z]>1e-11]**2).mean()),rm[z].mean()))
    if n=='00051':
        # trace cell gid 3, k 94, j 33, i 267 of the binary (indices may count 3 ghost cells): take the block directly
        B=h['mb_data']; v=bc.read_binary(R+'/bin/t9l62.vet.%s.bin'%n); ng=3; d=np.asarray(B['dens'][3],float); print('dens at [94,33,267] %.4e ; at [91,30,264] %.4e (trace: 1.19e-10 ; i+1: 2.71e-11)'%(d[94,33,267],d[91,30,264]))
        off=min((0,3),key=lambda q:abs(np.log(d[94-q,33-q,267-q]/1.19e-10))); print('index offset used',off)
        a=[np.asarray(B[k][3],float) for k in('dens','velx','vely','velz','eint')]+[np.asarray(v['mb_data'][k][3],float) for k in('vet_e','vet_f1')]
        with open('/resnick/scratch/jingze/plume_1216/slice_00051_gid3.txt','w') as o:
            o.write('# old t9 dump 00051 (c6441 = the start of the trace), block gid 3; k j i as in the trace (offset %d); r cm, rho, eint, T K, v_r v_th v_ph, E erg/cc, F_r, kappa_R, kappa_P, tau_R per cell (radial)\n'%off)
            for k in range(91,98):
                for j in range(30,37):
                    for i in range(260,275):
                        q=(k-off,j-off,i-off); rr,v1,v2,v3,e,E,Fr=[x[q] for x in a]; TT=(2/3.)*e*ana.MUK/rr; kr=float(K(np.array([rr]),np.array([TT]))[0]); kp=float(P(np.array([rr]),np.array([TT]))[0]); ii=i-off
                        l='%d %d %d %.5e %.4e %.4e %.5e %+.3e %+.3e %+.3e %.4e %+.4e %.4e %.4e %.3e'%(k,j,i,r[ii],rr,e,TT,v1,v2,v3,E,Fr,kr,kp,kr*rr*(xf[ii+1]-xf[ii])); o.write(l+'\n')
                        if k==94 and j==33 and 263<=i<=271: print('  slice',l)
        TT=np.array([4000,5000,6000,6500,7000,7500,8000,9000,10000,12000,15000.]); print('   kappa_R, kappa_P at rho 1.19e-10:'); [print('    T %6.0f  kappa_R %.3e kappa_P %.3e'%(t,float(K(np.array([1.19e-10]),np.array([t]))[0]),float(P(np.array([1.19e-10]),np.array([t]))[0]))) for t in TT]
print('END')
