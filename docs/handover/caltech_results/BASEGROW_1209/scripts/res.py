import numpy as np,os
B='/resnick/scratch/jingze/basegrow_1209/'; out=[]
def P(*x): l=' '.join(map(str,x)); print(l); out.append(l)
P('# v_r KE below r = 7.87e11 cm, kh in waves per 0.349 rad (half wedges: only even kh exist); NL = cells per 0.349 rad')
for n,nl in (('W05',128),('M35C',128),('W1',256),('W1R2',256),('W1E',256),('W1L',256),('W2',512)):
    if not os.path.exists(B+f'res_{n}.npz'): continue
    z=np.load(B+f'res_{n}.npz'); t=z['t']; S=z['S'].sum(1)
    P(f'== {n} NL {nl}')
    for T in (5e4,1e5,1.5e5,2e5,2.5e5,3e5,3.5e5):
        i=abs(t-T).argmin()
        if abs(t[i]-T)>8e3: continue
        s=S[i].copy(); hi=s.copy(); hi[:7]=0; P(f'  t {t[i]:.2e} KE(kh>=7) {hi.sum():.2e} peak kh {hi.argmax()} 10/90% kh {np.searchsorted(np.cumsum(hi),hi.sum()*.1)}-{np.searchsorted(np.cumsum(hi),hi.sum()*.9)} KE(kh<7) {s[:7].sum():.2e}')
    for w in ((1.1e5,1.9e5),(1.9e5,2.6e5),(2.8e5,3.5e5)):
        q=(t>w[0])&(t<w[1])
        if q.sum()<5: continue
        g=[]
        for k in (8,10,12,14,16,18,20,22,24,26,28,32,36,40,46):
            e=S[q][:,k-1:k+1].sum(1); g.append(f'{k}:{np.polyfit(t[q],np.log(e+1e-99),1)[0]/2:+.1e}')
        P(f'  amplitude growth rate {w[0]:.1e}-{w[1]:.1e}:',' '.join(g))
open(B+'out/resolution_runs.txt','w').write('\n'.join(out)+'\n')
