import re,numpy as np,glob,sys
F='/resnick/scratch/jingze/fsd2long_1210/runs/'; R=lambda d:np.vstack([[[float(v) for v in l.split()] for l in open(p+'/t9l62.user.hst') if l[0]!='#'] for p in d])
A=R(['runs/c8L']); B=R([F+'fsd1',F+'fsd1L'])
for k,n in((3,'L_mid'),(5,'L_top')): y=A[:,k]/np.interp(A[:,0],B[:,0],B[:,k])-1; print(n,'c8L / fsd1 - 1 (%%): at 300 %+.4f, largest %+.4f at cycle %d'%(100*y[-1],100*y[np.abs(y).argmax()],np.abs(y).argmax()+1))
L=open('runs/c8L/log').read(); t=[float(e) for e in re.findall(r'^elapsed=(\S+) cycle',L,re.M)]; print('c8L median s/cycle %.3f'%np.median(np.diff(t)[3:-1]),'CW',len([l for l in L.splitlines() if 'CLEAN WARNING' in l and 'restart:' not in l]),'RETRY',len(re.findall('^DT_RETRY',L,re.M)))
sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
cy=lambda p:int(re.search(rb'cycle=\s*(\d+)',open(p,'rb').read(4096))[1])-32253; f={cy(p):p for p in glob.glob('runs/c8L/bin/*.vet_e.*.bin')}; g={cy(p):p for d in(F+'fsd1',F+'fsd1L') for p in glob.glob(d+'/bin/*.vet_e.*.bin')}
J=[(242+q)%256 for q in range(24)]; P={'seam':lambda x:x[8:36][:,J][...,402:436],'spot2':lambda x:x[18:43,44:69,407:432]}
for q,c in P.items():
    a=np.array([c(vett.read_bin(f[n])['vet_e']) for n in range(293,301)],float); b=np.array([c(vett.read_bin(g[n])['vet_e']) for n in range(292,301)],float); fl=np.abs(np.diff(np.log(b),axis=0)).max(0)>.01; d=np.abs(a.mean(0)/b[1:].mean(0)-1)[fl]; print(q,'fsd1 cells that step by > 1 %% in 293-300: %d; mean E of c8L against fsd1 there: median %.2f %%, largest %.1f %%'%(fl.sum(),100*np.median(d) if fl.any() else 0,100*d.max() if fl.any() else 0))
