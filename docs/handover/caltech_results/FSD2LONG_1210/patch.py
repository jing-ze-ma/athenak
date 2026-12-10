import sys,glob,re,numpy as np; sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
S='/resnick/scratch/jingze/'; cy=lambda p:int(re.search(rb'cycle=\s*(\d+)',open(p,'rb').read(4096))[1])-32253; R={'1 sweep, today (v_t)':['sch_1210/runs/v_t'],'1 sweep, new SC (v_2)':['sch_1210/runs/v_2'],'1 sweep, bud1':['sweeps_1210/runs/bud1'],'2 sweeps, today (sw2)':['sweeps_1210/runs/sw2','fsd2long_1210/runs/sw2L'],'2 sweeps, fsd2':['facesurf_1210/runs/fsd2','fsd2long_1210/runs/fsd2L'],'2 sweeps, rfsd2':['facesurf_1210/runs/rfsd2']}
for a,D in R.items():
    f={cy(p):p for d in D for p in glob.glob(S+d+'/bin/*.vet_e.*.bin')}; n=sorted(f); P={}
    for c in n: P[c]=vett.read_bin(f[c])['vet_e'][14:30,[248,249,250,251,252,253,254,255,0,1,2,3]][...,408:430].astype(float)
    st={c:np.abs(np.log(P[c]/P[c-1])).max() for c in n if c-1 in P}; q=[]
    for w in range(1,121,8):
        v=[st[c] for c in range(w,w+8) if c in st]
        if v: q.append('%d-%d %.3f'%(w,w+7,max(v)))
    print(a,'| largest step in the patch:',', '.join(q))
    if 112 in P or 40 in P:
        e=120 if 120 in P else 40; s=[c for c in range(e-11,e+1) if c in P]; i=np.unravel_index(np.abs(np.log(P[s[-1]]/P[s[-2]])).argmax(),P[e].shape); print('      strongest cell, E:',' '.join('%.3g'%P[c][i] for c in s))
