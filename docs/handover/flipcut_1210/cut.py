# cut.py VETT_DIR OUT.npz MODE FOLDER...   cut-outs round the new flip of rfsd2, indices counted from 0; theta and phi wrap (j 256 = j 0: the star is periodic in theta)
# mode E: vet_e of every cycle | state: last hydro_w and vet, large block | all: every *.cw *.cv *.cj *.cg *.vet_e dump, small block
import sys,os,re,glob,numpy as np; sys.path.insert(0,sys.argv[1]); import vett
out,mode,D=sys.argv[2],sys.argv[3],sys.argv[4:]; q=os.environ.get('BLOCK'); B=[int(x) for x in q.split(',')] if q else ([2,42,216,272,360,464] if mode=='state' else [8,36,232,264,396,444] if mode=='E' else [12,32,240,264,404,436]); C=lambda a:a[:,:,B[4]:B[5]].take(range(B[2],B[3]),1,mode='wrap').take(range(B[0],B[1]),0,mode='wrap'); o={'block':np.array(B)}
cyc=lambda p:int(re.search(rb'cycle=\s*(\d+)',open(p,'rb').read(4096))[1]); F=lambda v:{cyc(p):p for d in D for p in sorted(glob.glob(d+'/bin/*.%s.*.bin'%v))}
if mode=='state':
    for v in('hydro_w','vet'):
        f=F(v); c=max(f); z=vett.read_bin(f[c]); o[v+'_cycle']=c; o['time']=z['time']
        for n,a in z.items():
            if isinstance(a,np.ndarray) and a.ndim==3: o[n]=C(a); o['shell_median_'+n]=np.median(a.reshape(-1,a.shape[-1]),0)
            elif isinstance(a,np.ndarray) and a.ndim==1: o.setdefault(n,a)
else:
    for v in(('vet_e',) if mode=='E' else('cw','cv','cj','cg','vet_e')):
        f=F(v); c=sorted(f); o[v+'_cycles']=np.array(c); R={}; t=[]
        for m in c:
            z=vett.read_bin(f[m]); t.append(z['time'])
            for n,a in z.items():
                if isinstance(a,np.ndarray) and a.ndim==3: R.setdefault(n,[]).append(C(a))
        o[v+'_time']=np.array(t); o.update({(v+'_'+n):np.array(a) for n,a in R.items()})
np.savez_compressed(out,**o); print(out,mode,B,{k:getattr(v,'shape',v) for k,v in o.items()},'%.1f MB'%(os.path.getsize(out)/1e6))
