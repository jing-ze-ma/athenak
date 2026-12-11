import sys,glob,re,numpy as np; sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
cy=lambda p:int(re.search(rb'cycle=\s*(\d+)',open(p,'rb').read(4096))[1])-32253
for a,b in (('runs/t9B2','/resnick/scratch/jingze/nf_1210/runs/t9B'),('runs/t9C2','/resnick/scratch/jingze/nf2_1210/runs/t9C'),('/resnick/scratch/jingze/nf2_1210/runs/t9C','/resnick/scratch/jingze/nf_1210/runs/t9B')):
    f={cy(p):p for p in glob.glob(a+'/bin/*.vet_e.*.bin')}; g={cy(p):p for p in glob.glob(b+'/bin/*.vet_e.*.bin')}
    x=vett.read_bin(f[1])['vet_e'].astype(float); y=vett.read_bin(g[1])['vet_e'].astype(float); d=np.abs(np.log(x/y)); s=d.mean((0,1))
    w=np.unravel_index(d.argmax(),d.shape); print(a.split('/')[-1],'vs',b.split('/')[-1],'cycle 1: median %.2e, 99.9%% %.2e, max %.2e at %s; cells > 1e-6: %d, > 1e-3: %d; shell of max-mean %d'%(np.median(d),np.percentile(d,99.9),d.max(),w,(d>1e-6).sum(),(d>1e-3).sum(),s.argmax()))
