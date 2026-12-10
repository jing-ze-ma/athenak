# 09gg: wall.py LABEL RSTAR HYDRO VET [TENSOR]: phi means of theta rows 1-4 from each wall against the middle half's rows
import sys,argparse,contextlib,io,numpy as np; sys.path.insert(0,'.'); V='/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'; sys.path.insert(0,V); import vett,lat_chi as L
lab,Rs=sys.argv[1],float(sys.argv[2]); T_='/resnick/groups/carnegie_poc/jingze/fresh_prod_1120/tables/rosseland_mesakap_gs98_x0.70_z0.02.txt'
with contextlib.redirect_stdout(io.StringIO()): h,deck,tab,rf,_,tu,du,ku,gm1=L.load(argparse.Namespace(dump=sys.argv[3],vett=V,grid=None,table=T_))
x=vett.read_bin(sys.argv[4]); assert x['cycle']==h['cycle']; c=float(deck['rad_vet']['c_light']); gm=float(deck['problem']['star_gm']); r=.5*(rf[1:]+rf[:-1]); g=gm/r**2; me=deck['mesh']; print(f"{lab} cycle {h['cycle']} t {h['time']:.4e}; ix2_bc {me.get('ix2_bc')} ox2_bc {me.get('ox2_bc')}; nx2 {h['dens'].shape[1]}")
d=h['dens'].astype(float); chi=d*ku*L.kappa(tab,gm1*h['eint']/d*tu,d*du); tau=np.cumsum((chi.mean((0,1))*np.diff(rf))[::-1])[::-1]; E=x['vet_e'].astype(float); F=x['vet_f1'].astype(float); Fc=F-4/3*E*h['velx']
Q={'E':E.mean(0),'F_r':F.mean(0)}; Q['F_r/(cE)']=Q['F_r']/(c*Q['E']); Q['rho']=d.mean(0); Q['v_r']=h['velx'].astype(float).mean(0); Q['force/g']=(chi*Fc/c).mean(0)/Q['rho']/g
if len(sys.argv)>5: t=vett.read_bin(sys.argv[5]); assert t['cycle']==h['cycle']; Q['P_rr/E']=(t['vet_d11']*E).mean(0)/Q['E']
n2=d.shape[1]; mid=slice(n2//4,3*n2//4); sh=np.where(tau<10)[0]; rows=[0,1,2,3,n2-4,n2-3,n2-2,n2-1]; nm=['lo1','lo2','lo3','lo4','hi4','hi3','hi2','hi1']; D={}; S={}
for k,q in Q.items(): m=q[mid].mean(0); s=q[mid].std(0); D[k]=(q[rows]-m)/(np.abs(m) if k!='v_r' else np.maximum(np.abs(m),1e3)); S[k]=(q[rows]-m)/np.maximum(s,1e-300)
def longest(b): # longest run of neighbouring shells
    best=(0,0); n=0
    for i in range(len(b)): n=n+1 if b[i] else 0; best=max(best,(n,i))
    return best
print('reading: row 1 or 2 off by > 10 % in E or F_r AND > 3 spreads, over >= 5 neighbouring shells, tau > .01')
for k in('E','F_r'):
    for j in(0,1,6,7):
        b=(np.abs(D[k][j])>.1)&(np.abs(S[k][j])>3); a=b&(tau>.01)&(tau<10); o=b&(tau<=.01); n,i=longest(a); m,i2=longest(o); print(f'  {k:4s} {nm[j]}: tau .01-10: shells {a.sum()} longest run {n}'+(f' (to shell {i}, tau {tau[i]:.2g}, {100*D[k][j][i]:+.0f} %)' if n else '')+f' | tau < .01: {o.sum()} longest {m} | largest |dev| at tau .01-10 {100*np.abs(D[k][j][(tau>.01)&(tau<10)]).max():.1f} % ({np.abs(S[k][j][(tau>.01)&(tau<10)]).max():.1f} spreads)')
print('mean signed deviation over tau .01-10 (%), rows',nm)
w=(tau>.01)&(tau<10)
for k in Q: print(f'  {k:9s}',' '.join('%+6.2f'%(100*z) for z in D[k][:,w].mean(1)),'| in spreads, rms',' '.join('%5.2f'%np.sqrt((z**2).mean()) for z in S[k][:,w]))
print('per shell: i tau r/R | for each quantity rows',nm,'(dev % / spreads)')
for i in sh: print(f'{i} {tau[i]:.3g} {r[i]/Rs:.3f} | '+' | '.join(k+' '+' '.join(f'{100*D[k][j][i]:+.1f}/{S[k][j][i]:+.1f}' for j in range(8)) for k in Q))
