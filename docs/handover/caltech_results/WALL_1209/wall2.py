# row-to-row jumps at the theta walls against the middle's own neighbouring-row differences
import sys,argparse,contextlib,io,numpy as np; sys.path.insert(0,'.'); V='/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'; sys.path.insert(0,V); import vett,lat_chi as L
lab=sys.argv[1]; T_='/resnick/groups/carnegie_poc/jingze/fresh_prod_1120/tables/rosseland_mesakap_gs98_x0.70_z0.02.txt'
with contextlib.redirect_stdout(io.StringIO()): h,deck,tab,rf,_,tu,du,ku,gm1=L.load(argparse.Namespace(dump=sys.argv[2],vett=V,grid=None,table=T_))
x=vett.read_bin(sys.argv[3]); d=h['dens'].astype(float); chi=d*ku*L.kappa(tab,gm1*h['eint']/d*tu,d*du); tau=np.cumsum((chi.mean((0,1))*np.diff(rf))[::-1])[::-1]; E=x['vet_e'].astype(float); c=float(deck['rad_vet']['c_light']); a=4/3*E*h['velx']
Q={'E':E,'F_r':x['vet_f1'].astype(float),'phi_r (energy flux)':x['vet_phi1'].astype(float),'F_r comoving':x['vet_f1']-a,'phi_r comoving':x['vet_phi1']-a,'rho':d,'v_r':h['velx'].astype(float)}
if 'vet_jr' in x: Q['J rays']=x['vet_jr'].astype(float)
print(lab,'cycle',h['cycle']); n2=d.shape[1]; mid=slice(n2//4,3*n2//4)
for lo,hi in((3,10),(1,3),(.1,1),(.01,.1),(1e-4,.01)):
    s=(tau>lo)&(tau<=hi); 
    if not s.any(): continue
    print(f' tau {lo:g}-{hi:g}, {s.sum()} shells: (row a - row b)/middle mean, % (over rms of neighbouring-row differences in the middle)')
    for k,q in Q.items():
        m=q.mean(0)[:,s]; mm=np.abs(m[mid].mean(0)); dd=np.sqrt((np.diff(m[mid],axis=0)**2).mean(0)); o=[]
        for p,r in((0,1),(1,2),(2,3),(n2-1,n2-2),(n2-2,n2-3),(0,n2-1)): z=(m[p]-m[r]); o.append(f'{100*np.mean(z/mm):+.1f} ({np.mean(z/dd):+.1f})')
        print(f'   {k:20s} lo 1-2: {o[0]} 2-3: {o[1]} 3-4: {o[2]} | hi 1-2: {o[3]} 2-3: {o[4]} | across the wrap lo1-hi1: {o[5]}')
