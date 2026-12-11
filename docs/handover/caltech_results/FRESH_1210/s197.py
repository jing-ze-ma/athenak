import re,glob,sys,numpy as np; sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
cy=lambda p:int(re.search(rb'cycle=\s*(\d+)',open(p,'rb').read(4096))[1])
g=lambda n,c:[p for p in glob.glob('runs/%s/bin/*.vet_e.*.bin'%n) if cy(p)==c][0]
x1=np.loadtxt('runs/t9T/t9l62.x1grid.txt',comments='#') if False else None
for c in (100,200):
    a=vett.read_bin(g('t9F',c))['vet_e'].astype(float); b=vett.read_bin(g('t9T',c))['vet_e'].astype(float); r=a.mean((0,1))/b.mean((0,1))-1
    print('cycle',c,'shells with |shell mean E ratio - 1| > 5 %:',[(i,round(100*r[i],1)) for i in np.where(np.abs(r)>.05)[0]])
    q=a[...,197]/b[...,197]; print('   shell 197: cell ratio t9F/t9T median %.3f, 1%% %.3f, 99%% %.3f, max %.3f; t9T shell mean E %.3e vs neighbours 195,199: %.3e %.3e'%(np.median(q),np.percentile(q,1),np.percentile(q,99),q.max(),b[...,197].mean(),b[...,195].mean(),b[...,199].mean()))
