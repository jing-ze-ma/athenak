import glob,sys,numpy as np; sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
W='/resnick/scratch/jingze/cand4_1209/runs/'; c0=32053; g=lambda a,p:{int((x:=vett.read_bin(f))['cycle'])-c0:x for f in sorted(glob.glob(f'{W}{a}/bin/*.{p}.*.bin'))}
A={k:v['vet_e'] for k,v in g('fl_t9_new','vet').items()}; B={k:v['vet_e'] for k,v in g('fl_t9_new9','vet').items()}; O={k:v['vet_e'] for k,v in g('fl_t9_old','vet').items()}
def out(E): # period-2 measure: mean over n=5..12 of signed alternating part
    y={n:np.log(E[n]/E[n-1]) for n in range(4,13)}; s=sum((-1)**n*y[n] for n in range(5,13))/8; return s-np.median(s.reshape(-1,s.shape[-1]),0)
for nm,E in(('old 1e-7',O),('new 1e-7',A),('new 1e-9',B)):
    s=np.abs(out(E)); print(nm,'steady alternating part of ln E: cells > 0.05:',int((s>.05).sum()),'> 0.2:',int((s>.2).sum()),'max %.3f'%s.max(),'worst',[tuple(int(q) for q in np.unravel_index(i,s.shape)) for i in np.argsort(s.ravel())[::-1][:6]],flush=True)
    if nm=='new 1e-9': w=[np.unravel_index(i,s.shape) for i in np.argsort(s.ravel())[::-1][:3]]
H=g('fl_t9_new9','hydro_w')
for p in w+[(290,34,134)]:
    p=tuple(int(q) for q in p); print('cell (k,j,i)',p); print('  E  1e-9',' '.join('%.3f'%(B[n][p]/B[1][p]) for n in range(1,13))); print('  E  1e-7',' '.join('%.3f'%(A[n][p]/A[1][p]) for n in range(1,13)))
    T=lambda n,q:H[n]['eint'][q]/H[n]['dens'][q]
    print('  T  1e-9',' '.join('%.3f'%(T(n,p)/T(1,p)) for n in range(1,13))); print('  rho    ',' '.join('%.3f'%(H[n]['dens'][p]/H[1]['dens'][p]) for n in range(1,13))); print('  v_r    ',' '.join('%.2e'%H[n]['velx'][p] for n in range(1,13)))
    k,j,i=p; print('  rho along r, i-3..i+3, n=12',' '.join('%.1e'%H[12]['dens'][k,j,q] for q in range(i-3,i+4)),'| T/T(cell)',' '.join('%.2f'%(T(12,(k,j,q))/T(12,p)) for q in range(i-3,i+4)))
    for q in((k,j,i+1),(k,j,i-1)): print('   neighbour i%+d E'%(q[2]-i),' '.join('%.3f'%(B[n][q]/B[1][q]) for n in range(1,13)))
