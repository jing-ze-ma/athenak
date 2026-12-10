import sys,glob,re,numpy as np; sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
C=[(175,32,149),(174,31,149),(174,32,149),(175,33,149),(175,34,149),(174,33,149)]
for a in('sw1','sw2'):
    f={int(re.search(rb'cycle=\s*(\d+)',open(p,'rb').read(4096))[1])-32253:p for p in sorted(glob.glob(f'runs/{a}/bin/*.vet_e.*.bin'))}; E=[vett.read_bin(f[n])['vet_e'] for n in sorted(f)]
    for c in C: e=np.array([x[c] for x in E],float); d=np.diff(np.log(e)); print(a,c,'E',' '.join('%.2e'%v for v in e[::1]),'| largest step %.2f at cycle %d'%(np.abs(d).max(),sorted(f)[1:][np.abs(d).argmax()]))
    n=sorted(f); X=np.array([np.array([(np.abs(np.log(E[i]/E[i-1]))>z).sum() for z in(.05,.5,1)]) for i in range(1,len(E))]); print(a,'cells with one step > .05, per cycle:',X[:,0].tolist(),'> .5:',X[:,1].tolist(),'> 1:',X[:,2].tolist())
