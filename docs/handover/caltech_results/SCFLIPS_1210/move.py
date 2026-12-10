import sys,glob,re,numpy as np; sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
B={}
for a in('v_2','v_t'):
    f={int(re.search(rb'cycle=\s*(\d+)',open(p,'rb').read(4096))[1])-32253:p for p in glob.glob(f'../runs/{a}/bin/*.vet_e.*.bin')}; o=[]
    for n in(20,40,60,80,100,110,115,119):
        x=np.log(vett.read_bin(f[n])['vet_e'].astype(float)/vett.read_bin(f[n-1])['vet_e']); x=np.abs(x-np.median(x.reshape(-1,x.shape[-1]),0)); i=np.unravel_index(x.argmax(),x.shape); o.append('%d: > 5 %% %d, > 1 %% %d, > 1e-3 %d, largest %.2f at %s'%(n,(x>.05).sum(),(x>.01).sum(),(x>1e-3).sum(),x.max(),tuple(int(v) for v in i)))
    print(a,'cells with one step, by cycle:'); [print('   ',q) for q in o]
