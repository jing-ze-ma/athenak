import sys,glob,re,numpy as np; sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
F='/resnick/scratch/jingze/fsd2long_1210/runs/'; D={'fsd1':[F+'fsd1',F+'fsd1L'],'now1':[F+'now1'],'os1n':['runs/os1n'],'os1':['runs/os1']}; cy=lambda p:int(re.search(rb'cycle=\s*(\d+)',open(p,'rb').read(4096))[1])-32253; J=[(248+q)%256 for q in range(12)]; P={'seam':lambda x:x[14:30][:,J][...,408:430],'spot 2':lambda x:x[18:43,44:69,407:432]}
for a in sys.argv[1:]:
    f={cy(p):p for d in D[a] for p in glob.glob(d+'/bin/*.vet_e.*.bin')}; n=[c for c in range(1,301) if c in f]; B={q:[] for q in P}
    for c in n:
        e=np.log(vett.read_bin(f[c])['vet_e'].astype(float))
        for q in P: B[q].append(P[q](e).copy())
    for q in P:
        E=np.array(B[q]); s=np.abs(np.diff(E,axis=0)).reshape(len(n)-1,-1).max(1); o=[]
        for w in range(1,300,8):
            i=[k for k in range(len(s)) if w<=n[k+1]<=w+7]
            if len(i)<4: continue
            S=s[i].max(); X=E[max(i[0]-8,0):i[-1]+2]; t=np.arange(len(X))-(len(X)-1)/2; T=t[:,None,None,None]; x=(X-X.mean(0)-T*(T*X).sum(0)/(t**2).sum()).reshape(len(X),-1); h=np.hanning(len(X)+2)[1:-1]; g=np.linspace(60,180,241); p=[(np.abs((x*(h*np.exp(-1j*np.deg2rad(v)*np.arange(len(X))))[:,None]).sum(0))**2).sum() for v in g]; o.append((w,S,g[int(np.argmax(p))]))
        print(a,q,'S (turn in degrees per cycle, from the window and the 8 cycles before) |',' '.join('%d-%d: %.4f (%.0f)'%(w,w+7,S,v) for w,S,v in o),flush=True)
