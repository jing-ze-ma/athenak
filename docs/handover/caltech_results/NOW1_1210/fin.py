import sys,glob,re,argparse,contextlib,io,numpy as np; V='/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'; sys.path[:0]=[V,'.']; import vett
src=open('min300.py').read(); i=src.index('C={}; Q={}'); exec(src[:i])
g=lambda ds:{cy(p):p for r in ds for p in glob.glob(S+r+'/bin/*.vet_e.*.bin')}; H=lambda r:{cy(p):p for p in glob.glob(S+r+'/bin/*.hydro_w.*.bin')}
def dep(p):
    with contextlib.redirect_stdout(io.StringIO()): h,_,tab,rf,_,tu,du,ku,gm1=L.load(argparse.Namespace(dump=p,vett=V,grid=None,table=T_))
    d=h['dens'].astype(float); return d*ku*L.kappa(tab,gm1*h['eint']/d*tu,d*du)*np.diff(rf)
n1=g(['fsd2long_1210/runs/now1']); vt=g(['sch_1210/runs/v_t']); x,y=vett.read_bin(n1[120])['vet_e'],vett.read_bin(vt[120])['vet_e']; print('now1 against v_t, vet_e at cycle 120: cells that differ',int((x!=y).sum()),'largest %.1e, median %.1e'%(np.abs(x/y-1).max(),np.median(np.abs(x/y-1))))
F={'now1':(n1,{120:H('sch_1210/runs/v_t')[120],300:H('fsd2long_1210/runs/now1')[300]}),'fsd1':(g(['fsd2long_1210/runs/fsd1','fsd2long_1210/runs/fsd1L']),{120:H('fsd2long_1210/runs/fsd1')[120],300:H('fsd2long_1210/runs/fsd1L')[300]})}
for a,(f,h) in F.items():
    for n in(120,300):
        t=dep(h[n]); q=ratio(vett.read_bin(f[n])['vet_e'].astype(float)); o=t>=10; print(f'{a} cycle {n}: opaque NOW: minima {int((o&(q<1)).sum())}, by > 5 % {int((o&(q<.95)).sum())}, > 10 % {int((o&(q<.9)).sum())}, > 2x {int((o&(q<.5)).sum())} | list of cycle 0: by > 5 % {int((op&(q<.95)).sum())}, > 2x {int((op&(q<.5)).sum())}'); print('     ',' '.join('%s:%.2f(%.0f)'%(tuple(int(v) for v in c),q[tuple(c)],t[tuple(c)]) for c in np.argwhere(o&(q<.95))[:25]))
rd=lambda p:{round((float(l.split()[0])-2.970084e6)/95.1):[float(v) for v in l.split()] for l in open(p) if l[0]!='#'}; R=lambda p:np.array([[float(v) for v in l.split()] for l in open(p) if l[0]!='#'])
A=np.vstack([R('runs/fsd1/t9l62.user.hst'),R('runs/fsd1L/t9l62.user.hst')]); B=R('runs/now1/t9l62.user.hst')
for k,n in((3,'L_mid'),(5,'L_top')): y=np.array([b[k] and np.interp(b[0],A[:,0],A[:,k])/b[k]-1 for b in B]); print(n,'fsd1 / now1 - 1 (%): at 60 120 180 240 300',' '.join('%+.4f'%(100*y[min(i,len(y))-1]) for i in(60,120,180,240,300)),'largest %+.4f'%(100*y[np.abs(y).argmax()]))
for a,D in(('now1',['now1']),('fsd1',['fsd1','fsd1L'])):
    d={}
    for r in D: Lg=open(f'runs/{r}/log').read(); t={int(c)-32253:float(e) for e,c in re.findall(r'^elapsed=(\S+) cycle=(\d+)',Lg,re.M)}; k=sorted(t); d.update({b:t[b]-t[a_] for a_,b in zip(k[3:],k[4:-1])}); print(r,'CW',Lg.count('CLEAN WARNING'),'RETRY',len(re.findall('^DT_RETRY',Lg,re.M)))
    print(a,'median s/cycle, 5-119: %.3f, 124-298: %.3f'%tuple(np.median([d[c] for c in range(*w) if c in d]) for w in((5,120),(124,299))))
