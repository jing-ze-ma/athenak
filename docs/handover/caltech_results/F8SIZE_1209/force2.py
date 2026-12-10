# force.py name=prefix,num ... : M = sum(chi Fcell)/sum(chi phi1) (c24's measure, adv. flux subtracted) per shell, all cells and cells with an UPPER-BOUND-free proxy of w = 0 at both x1 faces.
# w = smoothstep((g-.3)/.3), g = max(|H|/J, eps C1/1.5). |H|/J from phi/(cE) is in the dump; C1 is not. proxy A: |phi|/(cE) <= 0.3 in the cell and both radial neighbours. proxy B: A and tau > 3.
exec(open('/resnick/scratch/jingze/dev_1209/phot.py').read().split("for nm,P,ns in")[0])
c=2.99792458e10; out={}; names=[]
for a in sys.argv[1:]:
    nm,q=a.split('='); P,n=q.split(','); x=vett.read_bin(f'{P}.vet.{int(n):05d}.bin'); g=vett.read_bin(f'{P}.hydro_w.{int(n):05d}.bin'); r,rf=x['_x1v'],x['_x1f']; n2=g['dens'].shape[1]; th=np.linspace(1.39626340159546358,1.74532925199432953,n2+1); w=(np.cos(th[:-1])-np.cos(th[1:]))[None,:,None]
    tau,chi=tau1(g,r,np.diff(rf)); E=x['vet_e'].astype(float); phi=x['vet_phi1'].astype(float); ad=4/3*E*g['velx']; F=x['vet_f1']-ad; pc=phi-ad
    h=np.sqrt(phi**2+x['vet_phi2'].astype(float)**2+x['vet_phi3'].astype(float)**2)/(c*np.maximum(E,1e-300)); m=np.zeros_like(h); m[...,1:-1]=np.maximum(h[...,1:-1],np.maximum(h[...,:-2],h[...,2:])); A=m<=.3; B=A&(tau>3)
    S=lambda q:(q*w).sum((0,1)); R=lambda s:S(chi*F*s)/np.where(S(chi*pc*s)==0,np.nan,S(chi*pc*s)); out[nm]=(R(1.),R(A),S(chi*pc*A)/S(chi*pc),R(B),S(chi*pc*B)/S(chi*pc)); names.append(nm); print('#',nm,'t',x['time'],'cycle',x['cycle'])
print('shell | per run: M all | M proxyA (share of chi phi) | M proxyB (share)')
for i in range(236,262): print(i,' || '.join(f'{nm}: {o[0][i]:.4f} | {o[1][i]:.4f} ({o[2][i]:.2f}) | {o[3][i]:.4f} ({o[4][i]:.2f})' for nm,o in out.items()))
