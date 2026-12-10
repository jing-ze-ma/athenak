# force rule on real w (09dp/09dr): dump after the one probe step; cells w1m==0 & w1p==0; plus on/off bitwise
exec(open('/resnick/scratch/jingze/dev_1209/phot.py').read().split("for nm,P,ns in")[0])
import glob
c=2.99792458e10; W='/resnick/scratch/jingze/cand4_1209/runs/'; last=lambda d,v:sorted(glob.glob(f'{W}{d}/bin/m35mms.{v}.*.bin'))[-1]
for v in('hydro_w','vet'):
    a,b=vett.read_bin(last('w_P',v)),vett.read_bin(last('woff_P',v)); ks=[k for k in b if hasattr(b[k],'shape') and k[0]!='_']; print('on/off',v,'cycles',a['cycle'],b['cycle'],{k:bool(np.array_equal(a[k],b[k])) for k in ks},ks and a[ks[0]].dtype)
out={}
for nm in('P','H'):
    x=vett.read_bin(last('w_'+nm,'vet')); g=vett.read_bin(last('w_'+nm,'hydro_w')); assert x['cycle']==g['cycle']; r,rf=x['_x1v'],x['_x1f']; n2=g['dens'].shape[1]; th=np.linspace(1.39626340159546358,1.74532925199432953,n2+1); w=(np.cos(th[:-1])-np.cos(th[1:]))[None,:,None]; tau,chi=tau1(g,r,np.diff(rf)); E=x['vet_e'].astype(float); phi=x['vet_phi1'].astype(float); ad=4/3*E*g['velx']; F=x['vet_f1']-ad; pc=phi-ad
    h=np.sqrt(phi**2+x['vet_phi2'].astype(float)**2+x['vet_phi3'].astype(float)**2)/(c*np.maximum(E,1e-300)); m=np.zeros_like(h); m[...,1:-1]=np.maximum(h[...,1:-1],np.maximum(h[...,:-2],h[...,2:])); A=m<=.3; Z=(x['vet_w1m']==0)&(x['vet_w1p']==0); S=lambda q:(q*w).sum((0,1)); R=lambda s:S(chi*F*s)/np.where(S(chi*pc*s)==0,np.nan,S(chi*pc*s)); sh=lambda s:S(chi*pc*s)/S(chi*pc)
    out[nm]=dict(all=R(1.),z=R(Z),zs=sh(Z),zn=Z.sum((0,1)),pr=R(A),prs=sh(A),pw=R(A&~Z),pws=sh(A&~Z),tm=np.median(tau,(0,1))); print('#',nm,'t',x['time'],'cycle',x['cycle'])
for nm,o in out.items():
    print('##',nm,'shell tau_med | M(w=0) share ncells | M(proxy) share | M(proxy & w>0) share | M(all)')
    for i in range(236,262): print(i,f"{o['tm'][i]:.3g} | {o['z'][i]:.4f} {o['zs'][i]:.3f} {o['zn'][i]} | {o['pr'][i]:.4f} {o['prs'][i]:.3f} | {o['pw'][i]:.4f} {o['pws'][i]:.3f} | {o['all'][i]:.4f}", 'OK' if abs(o['z'][i]-1)<=.01 else 'OUT')
