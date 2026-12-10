import sys,glob,re,numpy as np; sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
a=sys.argv[1]; f={int(re.search(rb'cycle=\s*(\d+)',open(p,'rb').read(4096))[1])-32253:p for p in glob.glob(f'runs/{a}/bin/*.vet_e.*.bin')}; A={}
for w in(17,25,33):
    s=0.; e0=vett.read_bin(f[w-1])['vet_e'].astype(float)
    for n in range(w,w+8): e=vett.read_bin(f[n])['vet_e'].astype(float); s=s+(-1)**n*np.log(e/e0)/8; e0=e
    s=np.abs(s-np.median(s.reshape(-1,s.shape[-1]),0)); A[w]=s; c=np.argwhere((s>.05)); c=c[c[:,2]>=160]; G=[]
    for q in sorted(map(tuple,c),key=lambda q:-s[q]):
        for g in G:
            if any(abs(q[1]-r[1])<=6 and abs(q[2]-r[2])<=12 and min(abs(q[0]-r[0]),512-abs(q[0]-r[0]))<=8 for r in g): g.append(q); break
        else: G.append([q])
    print(a,f'cycles {w}-{w+7}, shells >= 160: {len(c)} cells in {len(G)} groups;',' | '.join(f'{len(g)} at k {min(r[0] for r in g)}-{max(r[0] for r in g)} j {min(r[1] for r in g)}-{max(r[1] for r in g)} i {min(r[2] for r in g)}-{max(r[2] for r in g)} largest {s[g[0]]:.3f}' for g in G[:8]),'| in theta rows 1-8 or 249-256:',int(((c[:,1]<8)|(c[:,1]>=248)).sum()),'| > .02: ',int((s[...,160:]>.02).sum()),'> .01:',int((s[...,160:]>.01).sum()))
p=np.unravel_index(A[33][...,160:].argmax(),A[33][...,160:].shape); p=(p[0],p[1],p[2]+160); E=[vett.read_bin(f[n])['vet_e'][p] for n in sorted(f)]; print('strongest',tuple(int(v) for v in p),'|s| in the three windows',' '.join('%.4f'%A[w][p] for w in A),'E',' '.join('%.3g'%v for v in E))
