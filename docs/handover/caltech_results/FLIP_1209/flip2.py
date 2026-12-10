# where the flips sit: share of cells with |s| > thr within 1 cell of a tile corner / edge, distance profile, list, time series
import sys,glob,numpy as np; sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
W='/resnick/scratch/jingze/cand4_1209/runs/'; S=sys.argv[1]; c0={'m35':157890,'t9':32053}[S]; TL=128; out=open(f'fliplist_{S}.txt','w')
for a in('old','new'):
    E={int((x:=vett.read_bin(f))['cycle'])-c0:x['vet_e'] for f in sorted(glob.glob(f'{W}fl_{S}_{a}/bin/*.vet.*.bin'))}; n3,n2,n1=E[12].shape; e=lambda q:np.minimum(q%TL,TL-1-q%TL); dj,dk=e(np.arange(n2)),e(np.arange(n3)); Dm=np.maximum(dk[:,None],dj[None]); Dn=np.minimum(dk[:,None],dj[None]); cor,edg=Dm<=1,(Dn<=1)&(Dm>1); N=n2*n3; tot={}
    for m in range(5,13):
        y=[E[q]/E[q-1]-1 for q in(m-2,m-1,m)]; s=.25*(y[2]-2*y[1]+y[0]); s-=np.median(s.reshape(-1,n1),0); b=np.abs(s)
        for th in(1e-3,1e-2,5e-2): c=(b>th).sum(2); q=tot.setdefault(th,np.zeros(4)); q+=[c.sum(),c[cor].sum(),c[edg].sum(),0]
        k,j,i=np.where(b>5e-2); o=np.argsort(b[k,j,i])[::-1][:40]
        for z in o: out.write(f'{S} {a} n {m} i {i[z]} j {j[z]} k {k[z]} s {s[k[z],j[z],i[z]]:+.3e} E {E[m][k[z],j[z],i[z]]:.3e} d_tile_j {dj[j[z]]} d_tile_k {dk[k[z]]}\n')
        if m==6: pk=np.unravel_index(b.argmax(),b.shape)
    print(a,'expected by area: corner %.4f edge %.4f'%(cor.mean(),edg.mean()))
    for th,q in tot.items(): print(f'  |s| > {th:g}: cell-cycles {int(q[0])}; corner {q[1]/max(q[0],1):.4f} ({q[1]/max(q[0],1)/cor.mean():.1f}x) edge {q[2]/max(q[0],1):.4f} ({q[2]/max(q[0],1)/edg.mean():.1f}x)')
    k,j,i=pk; print('  worst cell of n = 6 (k,j,i)',tuple(int(q) for q in pk),'E(n)/E(1), n = 1..12:',' '.join('%.4f'%(E[q][pk]/E[1][pk]) for q in range(1,13))); print('  its lateral neighbours at n = 6, E/E(cell):',np.round(E[6][max(k-2,0):k+3,max(j-2,0):j+3,i]/E[6][pk],2).tolist())
    if S=='m35':
        ms=np.zeros(8); 
        y=[E[q]/E[q-1]-1 for q in(10,11,12)]; s=.25*(y[2]-2*y[1]+y[0]); s-=np.median(s.reshape(-1,n1),0); r2=(s[...,240:270]**2).sum(2); print('  rms s (shells 240-269, n 12) by distance to the tile corner max(dj,dk) 0,1,2,4,8,16,32,60:',' '.join('%.2e'%np.sqrt(r2[Dm==q].mean()/30) for q in(0,1,2,4,8,16,32,60)),'| to the edge min(dj,dk):',' '.join('%.2e'%np.sqrt(r2[Dn==q].mean()/30) for q in(0,1,2,4,8,16,32,60)))
