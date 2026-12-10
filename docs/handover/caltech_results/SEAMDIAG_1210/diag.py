import glob,re,sys,numpy as np; sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
F='/resnick/scratch/jingze/fsd2long_1210/runs/'; cy=lambda p:int(re.search(rb'cycle=\s*(\d+)',open(p,'rb').read(4096))[1])-32253; J=[248,249,250,251,252,253,254,255,0,1,2,3]; P={'seam':lambda x:x[14:30][:,J][...,408:430],'spot 2':lambda x:x[18:43,44:69,407:432]}; S0={'seam':.054,'spot 2':.21}
E0=vett.read_bin([p for p in glob.glob(F+'fsd1L/bin/*.vet_e.*.bin') if cy(p)==300][0])['vet_e'].astype(float); R={}; M={}
for a in('c0','cN','cS'):
    f={cy(p)-300:p for p in glob.glob(f'runs/{a}/bin/*.vet_e.*.bin')}; e0=E0; s={q:{} for q in P}
    for n in range(1,41):
        e=vett.read_bin(f[n])['vet_e'].astype(float); y=np.abs(np.log(e/e0)); e0=e
        for q in P: s[q][n]=P[q](y).max()
    for q in P: R[a,q]=[max(s[q][n] for n in range(w,w+8)) for w in range(1,41,8)]; M[a,q]=P[q](e).mean(); print(a,q,'S per window:',' '.join('%.4f'%v for v in R[a,q]),'| last 12 cycles',' '.join('%.3f'%s[q][n] for n in range(29,41)))
if len(glob.glob(F+'a0/bin/*.vet_e.*.bin')):
    g={cy(p)-300:p for p in glob.glob(F+'a0/bin/*.vet_e.*.bin')}; f={cy(p)-300:p for p in glob.glob('runs/c0/bin/*.vet_e.*.bin')}
    for n in(1,2,10,40): x,y=vett.read_bin(g[n])['vet_e'],vett.read_bin(f[n])['vet_e']; print('c0 against a0 (c135), cycle',n,'cells that differ',int((x!=y).sum()),'largest %.1e'%np.abs(y/x-1).max())
for a in('cN','cS'):
    V=[]
    for q in P:
        c,k,s0=R['c0',q],R[a,q],S0[q]; ok=c[4]>=s0/2; v='CURED' if k[4]<=.1*s0 and k[4]<=.1*c[4] and k[4]<=k[3] else 'NOT CURED' if k[4]>.5*c[4] else 'WEAKER, NOT CURED'; V.append(v if ok else 'NO CONTROL'); print(a,q,'control counts' if ok else 'CONTROL DOES NOT COUNT',v,'| S/S0 %.3f S/control %.3f per cycle %.4f | mean E of the place against c0 %+.2f %%'%(k[4]/s0,k[4]/c[4],(k[4]/k[2])**(1/16),100*(M[a,q]/M['c0',q]-1)))
    print(a,'=>','CURES' if V==['CURED']*2 else "DOESN'T CURE" if 'NOT CURED' in V else 'UNDECIDED')
rd=lambda a:np.array([[float(v) for v in l.split()] for l in open(f'runs/{a}/t9l62.user.hst') if l[0]!='#']); B=rd('c0')
for a in('cN','cS'):
    A=rd(a); n=min(len(A),len(B)); print(a,'L_mid, L_top against c0 (%): end',' '.join('%+.4f'%(100*(A[n-1,k]/B[n-1,k]-1)) for k in(3,5)),'largest',' '.join('%+.4f'%(100*(A[:n,k]/B[:n,k]-1)[np.abs(A[:n,k]/B[:n,k]-1).argmax()]) for k in(3,5)))
for a in('c0','cN','cS'): L=open(f'runs/{a}/log').read(); t=[float(e) for e in re.findall(r'^elapsed=(\S+) cycle',L,re.M)]; I=[int(x) for x in re.findall(r'^CLEAN cycle \d+ t2s \d it \d+ \(sum (\d+)\)',L,re.M)]; print(a,'CW',L.count('CLEAN WARNING'),'RETRY',len(re.findall('^DT_RETRY',L,re.M)),'median s/cycle %.3f iterations per stage %.1f'%(np.median(np.diff(t)[2:-1]),np.mean(I)))
