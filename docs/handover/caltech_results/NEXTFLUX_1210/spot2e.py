# 09i1 rule (e): largest step |d ln E| per 8-cycle window in the seam patch (k14-29, j248-3, shells 408-429) and the second spot (k 8-52, j 34-78, shells 380-460); and cycle-5 difference t9B vs fsd1
import sys,glob,re,numpy as np; sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
F='/resnick/scratch/jingze/fsd2long_1210/runs/'; W='/resnick/scratch/jingze/nf_1210/runs/'; D={'fsd1':[F+'fsd1',F+'fsd1L'],'now1':[F+'now1'],'t9B':[W+'t9B',W+'t9BL']}
cy=lambda p:int(re.search(rb'cycle=\s*(\d+)',open(p,'rb').read(4096))[1])-32253; J=[(248+q)%256 for q in range(12)]
P={'seam':lambda x:x[14:30][:,J][...,408:430],'spot2':lambda x:x[8:53,34:79,380:461]}; R={}
for a in D:
    f={cy(p):p for d in D[a] for p in glob.glob(d+'/bin/*.vet_e.*.bin')}; n=sorted(c for c in f if 0<=c<=300); prev=None; s={q:{} for q in P}
    for c in n:
        e=np.log(vett.read_bin(f[c])['vet_e'].astype(float)); 
        if a in('fsd1','t9B') and c==5: R[a]=e
        if prev is not None and c==prev[0]+1:
            for q in P: w=(c-1)//8; s[q][w]=max(s[q].get(w,0),float(np.abs(P[q](e)-P[q](prev[1])).max()))
        prev=(c,e)
    for q in P: print(a,q,'cycles',n[0],'-',n[-1],'largest step over all windows %.4f (window %d-%d)'%max((v,8*w+1,8*w+8) for w,v in s[q].items()),'| per window:',' '.join('%.3f'%s[q][w] for w in sorted(s[q])),flush=True)
if len(R)==2: d=np.abs(R['t9B']-R['fsd1']); print('cycle 5 t9B vs fsd1: cells that differ %d of %d, largest |d ln E| %.3e'%((d>0).sum(),d.size,d.max()))
