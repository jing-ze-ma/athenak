import re,glob,sys,numpy as np; sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
cy=lambda p:int(re.search(rb'cycle=\s*(\d+)',open(p,'rb').read(4096))[1])
def E(d,c): return vett.read_bin([p for p in glob.glob(d+'/bin/*.vet_e.*.bin') if cy(p)==c][0])['vet_e'].astype(float).mean((0,1))
F='/resnick/scratch/jingze/fresh_1210/runs/'; T={c:E(F+'t9T',c) for c in (50,100)}
for n,d in [('t9F',F+'t9F')]+[(a,'runs/'+a) for a in ('sF-o','sF-c8','sF-fs','sF-fa')]:
    L=open(d+'/log').read(); t={int(c):float(e) for e,c in re.findall(r'^elapsed=(\S+) cycle=(\d+)',L,re.M)}; rc=re.findall(r'CLEAN ray cut cycle (\d+) shell (\S+) -> (\d+)',L)
    s=' '.join('c%d: %s'%(c,' '.join('%+.1f'%(100*(E(d,c)[i]/T[c][i]-1)) for i in range(194,200))) for c in (50,100))
    print('%-6s shell mean E / t9T - 1 (%%), shells 194..199 | %s | ray cut %s | s/cycle 20-99 %.3f'%(n,s,rc,np.median([t[k]-t[k-1] for k in range(20,100)])))
