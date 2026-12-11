import re,glob,sys,numpy as np; sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
cy=lambda p:int(re.search(rb'cycle=\s*(\d+)',open(p,'rb').read(4096))[1])
G=lambda d,c:vett.read_bin([p for p in glob.glob(d+'/bin/*.vet_e.*.bin') if cy(p)==c][0])['vet_e'].astype(float)
for c in (50,100):
    a=G('runs/sF-fa',c); b=G('/resnick/scratch/jingze/fresh_1210/runs/t9T',c); d=np.abs(np.log(a/b)); r=np.abs(a.mean((0,1))/b.mean((0,1))-1)
    print('cycle',c,'sF-fa vs t9T: cells that differ %d of %d, largest |d ln E| %.2e, median %.2e; largest shell-mean change %.2e at shell %d'%((a!=b).sum(),a.size,d.max(),np.median(d),r.max(),r.argmax()))
