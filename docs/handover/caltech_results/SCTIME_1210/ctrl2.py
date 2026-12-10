import glob,sys,numpy as np; sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
W='/resnick/scratch/jingze/scf_1209/runs/'; R={}
for a in('c_e051','c_trunk','c_t1','c_t2'):
    R[a]={}
    for p in sorted(glob.glob(W+a+'/bin/*.bin')):
        x=vett.read_bin(p)
        if int(x['cycle'])!=32254: continue
        for k,v in x.items():
            if isinstance(v,np.ndarray) and v.ndim==3: R[a][(p.split('/')[-1].split('.')[1],k,v.dtype.str)]=v
    print(a,'arrays at cycle 32254:',len(R[a]),sorted({(k[0],k[2]) for k in R[a]}))
def e(a,b):
    K=sorted(set(R[a])&set(R[b])); d=[k for k in K if not np.array_equal(R[a][k],R[b][k])]; q=[k for k in K if k[1]=='vet_e']; return f'{len(K)} arrays compared, {len(d)} differ; vet_e largest rel. diff '+' '.join('%.3e'%np.abs(R[a][k].astype(float)/R[b][k]-1).max() for k in q)
print('trunk arm vs e051223e2:',e('c_trunk','c_e051')); print('TABLE=1 vs trunk:',e('c_t1','c_trunk')); print('TABLE=2 vs trunk:',e('c_t2','c_trunk')); print('TABLE=1 vs 2:',e('c_t1','c_t2'))
