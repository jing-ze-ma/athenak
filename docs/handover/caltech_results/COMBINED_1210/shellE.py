import sys,glob,re,numpy as np; sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
cy=lambda p:int(re.search(rb'cycle=\s*(\d+)',open(p,'rb').read(4096))[1])-32253
def get(ds,c):
    for d in ds:
        for p in glob.glob(d+'/bin/*.vet_e.*.bin'):
            if cy(p)==c: return vett.read_bin(p)['vet_e'].astype(float)
N='/resnick/scratch/jingze/nf_1210/runs/'; X='runs/'
for c in (120,300):
    a=get([X+'t9C',X+'t9CL'],c).mean((0,1)); b=get([N+'t9B',N+'t9BL'],c).mean((0,1)); r=a/b-1; i=np.abs(r).argmax(); print('cycle %d: shell mean E t9C/t9B - 1: largest %+.3f %% at shell %d of %d; median |.| %.4f %%; shells > .1 %%: %d'%(c,100*r[i],i,len(r),100*np.median(np.abs(r)),(np.abs(r)>1e-3).sum()))
