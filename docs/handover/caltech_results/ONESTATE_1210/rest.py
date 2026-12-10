import sys,glob,re,argparse,contextlib,io,numpy as np; V='/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'; sys.path[:0]=[V,'.']; import vett,lat_chi as L
F='/resnick/scratch/jingze/fsd2long_1210/runs/'; D={'fsd1':[F+'fsd1',F+'fsd1L'],'now1':[F+'now1'],'os1n':['runs/os1n'],'os1':['runs/os1']}; T='/resnick/groups/carnegie_poc/jingze/fresh_prod_1120/tables/rosseland_mesakap_gs98_x0.70_z0.02.txt'; cy=lambda p:int(re.search(rb'cycle=\s*(\d+)',open(p,'rb').read(4096))[1])-32253
A=[a for a in('fsd1','now1','os1n','os1') if a in('fsd1','now1') or f'{a} COMPLETE' in open('status').read()]; H={a:np.vstack([[[float(v) for v in l.split()] for l in open(d+'/t9l62.user.hst') if l[0]!='#'] for d in D[a]]) for a in A}
for a in A[2:]:
    for b in('fsd1','now1'):
        for k,n in((3,'L_mid'),(5,'L_top')): y=H[a][:,k]/np.interp(H[a][:,0],H[b][:,0],H[b][:,k])-1; print(a,'/',b,n,'(%%): at 300 %+.4f, largest %+.4f at cycle %d'%(100*y[-1],100*y[np.abs(y).argmax()],np.abs(y).argmax()+1))
for a in A:
    d={}; I=[]; w=r=0
    for p in D[a]: Lg=open(p+'/log').read(); t={int(c)-32253:float(e) for e,c in re.findall(r'^elapsed=(\S+) cycle=(\d+)',Lg,re.M)}; k=sorted(t); d.update({y:t[y]-t[x] for x,y in zip(k[3:],k[4:-1])}); I+=[int(x) for x in re.findall(r'^CLEAN cycle \d+ t2s \d it \d+ \(sum (\d+)\)',Lg,re.M)]; w+=Lg.count('CLEAN WARNING'); r+=len(re.findall('^DT_RETRY',Lg,re.M))
    print(a,'median s/cycle 5-298: %.3f'%np.median(list(d.values())),'iterations per cycle %.0f'%(2*np.mean(I)),'CW',w,'RETRY',r)
M={}
for a in A:
    h=[p for d in D[a] for p in glob.glob(d+'/bin/*.hydro_w.*.bin') if cy(p)==300][0]; v=[p for d in D[a] for p in glob.glob(d+'/bin/*.vet.0*.bin') if cy(p)==300][0]
    with contextlib.redirect_stdout(io.StringIO()): q,deck,tab,rf,_,tu,du,ku,gm1=L.load(argparse.Namespace(dump=h,vett=V,grid=None,table=T))
    x=vett.read_bin(v); rho=q['dens'].astype(float); chi=rho*ku*L.kappa(tab,gm1*q['eint']/rho*tu,rho*du); E=x['vet_e'].astype(float); g=float(deck['problem']['star_gm'])/(.5*(rf[1:]+rf[:-1]))**2; c=float(deck['rad_vet']['c_light']); M[a]=(np.cumsum((chi.mean((0,1))*np.diff(rf))[::-1])[::-1],E.mean((0,1)),(chi*(x['vet_f1']-4/3*E*q['velx'])/c).mean((0,1))/rho.mean((0,1))/g)
for a in A[2:]:
    t,e,f=M['fsd1']; _,e2,f2=M[a]; s=np.where((t>.01)&(t<30))[0]; i=s[np.abs(e2/e-1)[s].argmax()]; j=s[np.abs(f2-f)[s].argmax()]; print(a,'against fsd1 at 300, tau .01-30: shell mean E %+.3f %% at shell %d (tau %.2g); push/g %+.4f (%.3f) at shell %d (tau %.2g)'%(100*(e2[i]/e[i]-1),i,t[i],f2[j]-f[j],f[j],j,t[j]))
