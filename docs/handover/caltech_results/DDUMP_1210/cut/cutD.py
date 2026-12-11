# cutD.py VETT_DIR OUTDIR RUN_FOLDER TAG   cut the 09i5 dumps (vet + vet_vet, cycles 155-175) to two small blocks per cycle; indices from 0, theta and phi wrap
import sys,os,re,glob,numpy as np; sys.path.insert(0,sys.argv[1]); import vett
od,D,tag=sys.argv[2],sys.argv[3],sys.argv[4]; os.makedirs(od,exist_ok=True)
BL={'seam':[8,34,239,267,403,437],'spot2':[17,43,42,69,402,436]}   # k0,k1,j0,j1,i0,i1 (j wraps: 256 = 0)
cyc=lambda p:int(re.search(rb'cycle=\s*(\d+)',open(p,'rb').read(4096))[1])
for pl,B in BL.items():
    C=lambda a:a[:,:,B[4]:B[5]].take(range(B[2],B[3]),1,mode='wrap').take(range(B[0],B[1]),0,mode='wrap'); o={'block':np.array(B)}
    for v in('vet','vet_vet'):
        f={cyc(p):p for p in sorted(glob.glob(D+'/bin/*.%s.*.bin'%v))}; c=sorted(f); o[v+'_cycles']=np.array(c); R={}; t=[]
        for m in c:
            z=vett.read_bin(f[m]); t.append(z['time'])
            for n,a in z.items():
                if isinstance(a,np.ndarray) and a.ndim==3: R.setdefault(n,[]).append(C(a))
                elif isinstance(a,np.ndarray) and a.ndim==1: o.setdefault(n,a)
        o[v+'_time']=np.array(t); o.update({(v+'_'+n):np.array(a) for n,a in R.items()})
    out='%s/%s_%s.npz'%(od,tag,pl); np.savez_compressed(out,**o); print(out,{k:getattr(x,'shape',x) for k,x in o.items()},'%.1f MB'%(os.path.getsize(out)/1e6),flush=True)
