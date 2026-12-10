# 09gk 1+2: faces and balance in theta rows 1-3 at both walls (probe dump of t9l62, all at cycle 32059)
import sys,argparse,contextlib,io,numpy as np; sys.path.insert(0,'.'); V='/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'; sys.path.insert(0,V); import vett,lat_chi as L
T_='/resnick/groups/carnegie_poc/jingze/fresh_prod_1120/tables/rosseland_mesakap_gs98_x0.70_z0.02.txt'; A='../runs/t9p/bin/t9l62'
with contextlib.redirect_stdout(io.StringIO()): h,deck,tab,rf,_,tu,du,ku,gm1=L.load(argparse.Namespace(dump=A+'.hydro_w.00287.bin',vett=V,grid=None,table=T_))
x=vett.read_bin(A+'.vet.00274.bin'); f=vett.read_bin(A+'.vet_face.00001.bin'); t=vett.read_bin(A+'.vet_vet.00065.bin'); assert len({h['cycle'],x['cycle'],f['cycle'],t['cycle']})==1
me=deck['mesh']; n3,n2,n1=h['dens'].shape; x2a=float(me['x2min']); dth=(float(me['x2max'])-x2a)/n2; thf=x2a+np.arange(n2+1)*dth; dmu=np.cos(thf[:-1])-np.cos(thf[1:]); dr=np.diff(rf); r=.5*(rf[1:]+rf[:-1]); ring=(rf[1:]**2-rf[:-1]**2)/2; vol=(rf[1:]**3-rf[:-1]**3)/3
P=lambda q:q.astype(float).mean(0); g=lambda k:P(x['vet_'+k]); chi=g('chi'); tau=np.cumsum((chi.mean(0)*dr)[::-1])[::-1]; E=g('e'); J=g('jr'); e1=P(f['vet_ex1']); fx1=P(f['vet_fx1']); f2=P(f['vet_fx2']); dE=np.gradient(E,r,axis=1)
Q={'phi_r cell':g('phi1'),'F_r cell':g('f1'),'ex1 (x1 face)':e1,'fx1 (x1 face)':fx1,'E':E,'J rays':J,'H_r/J rays (g1)':g('g1'),"|H'|/J":g('u1'),'C1/1.5':g('c1')/1.5,'w x1 low face':g('w1m'),'w theta low face':g('w2m'),'w theta high face':g('w2p'),'H+ theta':g('hp2'),'H- theta':g('hm2'),'H_th/J':g('hp2')+g('hm2'),'P_rr/E (D11)':P(t['vet_d11']),'D22':P(t['vet_d22']),'D12':P(t['vet_d12']),'-dE/dr/(3 chi) c':-dE/(3*chi)*float(deck['rad_vet']['c_light']),'chi':chi,'rho':P(h['dens']),'F_theta cell':g('f2'),'phi_theta cell':g('phi2'),'theta face flux low (fx2)':f2}
mid=slice(n2//4,3*n2//4); rows=[0,1,2,n2-3,n2-2,n2-1]; print('rows lo1 lo2 lo3 | hi3 hi2 hi1 | middle mean; phi and shell means')
w3p=[k for k in x if k.startswith('vet_')]; print('fields',w3p)
for lo,hi in((3,10),(1,3)):
    s=(tau>lo)&(tau<=hi); print(f'== tau {lo}-{hi}, {s.sum()} shells')
    for k,q in Q.items(): z=[q[j][s].mean() for j in rows]; print(f'  {k:28s}',' '.join('%+.4e'%v for v in z[:3]),'|',' '.join('%+.4e'%v for v in z[3:]),'| %+.4e'%q[mid][:,s].mean())
    # balance: L through x1 faces and theta faces per radian in phi
    Lr=e1*rf[:-1]**2*dmu[:,None]; net_r=np.zeros_like(Lr); net_r[:,:-1]=Lr[:,:-1]-Lr[:,1:]; Lt=f2*np.sin(thf[:-1])[:,None]*ring; up=np.roll(Lt,-1,0); up[-1]=f2[0]*np.sin(thf[-1])*ring; net_t=Lt-up; print('  balance of a row over these shells (per radian, light in - out): radial net | theta net | sum | radial flux through it'); i=np.where(s)[0]
    for j,nm in zip(rows,('lo1','lo2','lo3','hi3','hi2','hi1')): print(f'    {nm}: {net_r[j][i].sum():+.3e} | {net_t[j][i].sum():+.3e} | {(net_r+net_t)[j][i].sum():+.3e} | {Lr[j][i].mean():.3e}; theta faces low {Lt[j][i].sum():+.3e} high {up[j][i].sum():+.3e}')
    print(f'    middle mean: {net_r[mid][:,i].sum(1).mean():+.3e} | {net_t[mid][:,i].sum(1).mean():+.3e} | {(net_r+net_t)[mid][:,i].sum(1).mean():+.3e} | {Lr[mid][:,i].mean():.3e}; rms theta net {net_t[mid][:,i].sum(1).std():.3e}')
