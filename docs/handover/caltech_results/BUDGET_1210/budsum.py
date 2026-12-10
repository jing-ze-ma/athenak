import sys,numpy as np; sys.path.insert(0,'/resnick/scratch/jingze/cand4_1209/di/tests/vet_clean'); import budget as b
R,S=b.load('runs/bud1'); cells=[(175,32,149),(174,31,149),(174,32,149),(357,54,136)]
def heat(v): return v[10]+v[11]-.5*(v[7]**2+v[8]**2+v[9]**2)/v[6]-v[6]*v[14]
for c in cells:
    H=[]; P=[]; F=[]
    for n in range(32253,32293):
        o=b.cycle(R,S,n,c)
        if o is None: continue
        H.append((n,heat(S[(n,0,0)+c]),heat(S[(n,9,0)+c]))); P.append(o['parts']); F.append(o['F2'])
    h=np.array(H); P=np.array(P); e=h[:,1]; m=int(np.argmin(h[:,2])) if c!=cells[0] else 19; end=m+1; run=slice(0,end); print(f'cell {c}: heat {e[0]:.3e} -> {h[m,2]:.3e} over cycles 1-{end}: change {h[m,2]-e[0]:+.3e}; cycles with falling heat {int((h[run,2]<h[run,1]).sum())}')
    fall=(h[:,2]<h[:,1])&(np.arange(len(h))<end); L=(h[fall,2]-h[fall,1]).sum(); T=P[fall].sum(0); print('   over these falling cycles, terms / heat lost (- = out of the cell), heat lost %.3e'%-L); print('   face  '+' '.join('%8s'%x for x in b.PART)+'      all')
    for q in range(6): print('   '+b.FN[q]+' '+' '.join('%8.2f'%(v/-L) for v in T[q])+' %8.2f'%(T[q].sum()/-L))
    print('   sum   '+' '.join('%8.2f'%(v/-L) for v in T.sum(0))+' %8.2f'%(T.sum()/-L))
