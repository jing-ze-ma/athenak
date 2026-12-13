# rerun vs original: E of every cycle 5001..5018 (rerun: vet dumps; original: vet_e window files), max relative difference
import sys,glob,re,numpy as np; sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
run,rr=sys.argv[1],sys.argv[2]
cy=lambda p:int(re.search(rb'cycle=\s*(\d+)',open(p,'rb').read(4096))[1])
o={cy(p):p for p in glob.glob('/resnick/scratch/jingze/long_1212/runs/%s/bin/*.vet_e.*.bin'%run)}
r={cy(p):p for p in glob.glob(rr+'/bin/*.vet.*.bin')}
for c in sorted(set(o)&set(r)):
    a=vett.read_bin(o[c]); b=vett.read_bin(r[c]); ka='vet_e'; kb='vet_e' if 'vet_e' in b else [k for k in b if k.lower() in ('e','er','vet_e')][0]
    if ka not in a: continue
    x,y=a[ka].astype(float),b[kb].astype(float); print('cycle %d: %s, max rel diff %.3e'%(c,'BITWISE' if np.array_equal(x,y) else 'DIFF',np.max(np.abs(x-y)/np.abs(x))))
