import sys,glob,re,argparse,contextlib,io,numpy as np; V='/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'; sys.path[:0]=[V,'.']; import vett,lat_chi as L
T='/resnick/groups/carnegie_poc/jingze/fresh_prod_1120/bsg/rosseland_mesakap_gs98_x0.70_z0.008.txt'; c0=29657; cy=lambda p:int(re.search(rb'cycle=\s*(\d+)',open(p,'rb').read(4096))[1])-c0; A=('b0','b1'); H={}; N=None
for a in A:
    q=open(f'runs/{a}/bsg3d.user.hst').read().splitlines(); N=re.findall(r'\[\d+\]=(\S+)',[l for l in q if l[0]=='#'][-1]); H[a]=np.array([[float(v) for v in l.split()] for l in q if l[0]!='#'])
k=lambda n:N.index(n); print('columns',N)
for n in('L_top','L_mid','KE_int'): x,y=H['b0'][:,k(n)],H['b1'][:,k(n)]; print(n,'b0 at +50 +120 +300: %.4e %.4e %.4e | b1/b0 - 1 (%%): mean of 200-300 %+.4f, at 300 %+.4f, largest %+.4f at cycle %d'%(x[49],x[119],x[-1],100*(y[199:].mean()/x[199:].mean()-1),100*(y[-1]/x[-1]-1),100*(y/x-1)[np.abs(y/x-1).argmax()],np.abs(y/x-1).argmax()+1))
for a in A:
    G=open(f'runs/{a}/log').read(); R=[(int(c)-c0,float(e),float(d)) for e,c,d in re.findall(r'^elapsed=(\S+) cycle=(\d+) time=\S+ dt=(\S+)',G,re.M)]; t={c:e for c,e,d in R}; I={}
    for c,x,n in re.findall(r'^CLEAN cycle (\d+) t2s \d it \d+ \(sum (\d+)\).*solves (\d+)',G,re.M): I.setdefault(int(c)-c0,[]).append((int(x),int(n)))
    s=[t[c]-t[c-1] for c in range(64,120)]; i=[sum(q[0] for q in I[c]) for c in range(64,119) if c in I]; m={}
    for l in open(f'runs/{a}/smi.txt'):
        q=l.split(',')
        if len(q)==2 and q[1].strip().isdigit(): m[q[0]]=max(m.get(q[0],0),int(q[1]))
    z=[float(v) for v in re.findall(r'^CLEAN LZB cycle \d+ t2s 3 ledger (\S+)',G,re.M)]; e=[abs(float(v)) for v in re.findall(r'res_E[ =]+(\S+?)[,;\s]',G) if re.match(r'^[-+0-9.eE]+$',v)]
    print(a,'median s/cycle 64-119 %.3f mean %.3f iterations per cycle %.1f median dt %.3f'%(np.median(s),np.mean(s),np.mean(i),np.median([d for c,x,d in R])),'peak MiB',max(m.values()) if m else 0,'CW',G.count('CLEAN WARNING'),'RETRY',len(re.findall('^DT_RETRY',G,re.M)),(re.findall(r'stage fallbacks=\d+',G) or ['-'])[-1],'| LZ ledger change %.3e (first %.6e last %.6e)'%((z[-1]-z[0],z[0],z[-1]) if z else (0,0,0)),'| res_E lines %d largest %.2e'%(len(e),max(e) if e else 0)); print('   ',(re.findall(r'flux_cone: cell-solves cut=\d+',G) or ['-'])[-1],(re.findall(r'limited cells=\d+',G) or ['-'])[-1],'lines with res:',[l[:160] for l in G.splitlines() if 'res_' in l][:2])
M={}
for a in A:
    h=[p for p in glob.glob(f'runs/{a}/bin/*.hydro_w.*.bin') if cy(p)==300][0]; v=[p for p in glob.glob(f'runs/{a}/bin/*.vet.0*.bin') if cy(p)==300][0]
    with contextlib.redirect_stdout(io.StringIO()): q,deck,tab,rf,_,tu,du,ku,gm1=L.load(argparse.Namespace(dump=h,vett=V,grid=None,table=T))
    x=vett.read_bin(v); rho=q['dens'].astype(float); chi=rho*ku*L.kappa(tab,gm1*q['eint']/rho*tu,rho*du); t=chi*np.diff(rf); f=lambda a_,b:int(((a_>=3)&(b<=.1)).sum()+((b>=3)&(a_<=.1)).sum()); print(a,'at 300: faces chi dr >= 3 beside <= .1: r',f(t[...,1:],t[...,:-1]),'theta',f(t[:,1:],t[:,:-1]),'phi',f(t,np.roll(t,1,0))); E=x['vet_e'].astype(float); g=float(deck['problem']['star_gm'])/(.5*(rf[1:]+rf[:-1]))**2; c=float(deck['rad_vet']['c_light']); M[a]=(np.cumsum((chi.mean((0,1))*np.diff(rf))[::-1])[::-1],E.mean((0,1)),(chi*(x['vet_f1']-4/3*E*q['velx'])/c).mean((0,1))/rho.mean((0,1))/g)
t,e,f=M['b0']; _,e2,f2=M['b1']; s=np.where((t>.01)&(t<30))[0]; i=s[np.abs(e2/e-1)[s].argmax()]; j=s[np.abs(f2-f)[s].argmax()]; print('b1 against b0 at 300, tau .01-30: shell mean E %+.3f %% at shell %d (tau %.2g); push/g %+.4f (%.3f) at shell %d (tau %.2g)'%(100*(e2[i]/e[i]-1),i,t[i],f2[j]-f[j],f[j],j,t[j]))
