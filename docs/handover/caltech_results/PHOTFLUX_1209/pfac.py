exec(open('/resnick/scratch/jingze/dev_1209/phot.py').read().split("for nm,P,ns in")[0])
res=[]
for n in (13,14,16,18,19):
    k=24*n; x=vett.read_bin(f'{C}.vet.{k:05d}.bin'); g=vett.read_bin(f'{C}.hydro_w.{k:05d}.bin'); r,rf=x['_x1v'],x['_x1f']; n2=g['dens'].shape[1]; th=np.linspace(1.39626340159546358,1.74532925199432953,n2+1); w=(np.cos(th[:-1])-np.cos(th[1:]))[None,:,None]
    tau,chi=tau1(g,r,np.diff(rf)); phi=x['vet_phi1'].astype(float); F=x['vet_f1']-4/3*x['vet_e'].astype(float)*g['velx']
    h=lambda c,o:4*c*o/(c+o)**2
    p=np.ones_like(chi); p[...,1:-1]=.5*(h(chi[...,1:-1],chi[...,:-2])+h(chi[...,1:-1],chi[...,2:])); q=np.ones_like(chi); q[...,1:]=np.maximum(chi[...,1:]/chi[...,:-1],chi[...,:-1]/chi[...,1:])
    S=lambda a:(a*w).sum((0,1)); d=S(chi*phi); cell=F/phi; W=chi*phi*w
    corr=[]; slope=[]
    for i in range(len(r)):
        a,b,c_=1-p[...,i].ravel(),1-cell[...,i].ravel(),np.broadcast_to(W[...,i],p.shape[:2]).ravel(); ok=np.isfinite(b)&(abs(b)<3); a,b,c_=a[ok],b[ok],c_[ok]; am,bm=np.average(a,weights=c_),np.average(b,weights=c_); va=np.average((a-am)**2,weights=c_); co=np.average((a-am)*(b-bm),weights=c_); vb=np.average((b-bm)**2,weights=c_); corr.append(co/np.sqrt(va*vb+1e-300)); slope.append(co/(va+1e-300))
    res.append([S(chi*p*phi)/d,S(chi*F)/d,np.median(tau,(0,1)),*[np.percentile(q,z,axis=(0,1)) for z in(10,50,90)],np.array(corr),np.array(slope),S(chi*phi*(tau>3))/d,S(chi*p*phi*(tau>3))/np.maximum(S(chi*phi*(tau>3)),1e-300),S(chi*F*(tau>3))/np.maximum(S(chi*phi*(tau>3)),1e-300)])
R=np.array(res); m,s=R.mean(0),R.std(0)
print('# C trunk 893658b74, m35mms, 5 dumps (vet 312 336 384 432 456): mean (scatter). P = sum(chi p phi1)/sum(chi phi1); M = sum(chi Fcell)/sum(chi phi1). ratio = max(chi_i/chi_i-1, inverse), all columns. corr, slope = cell by cell (1-F/phi1) on (1-p), weighted with chi phi1. P3, M3: only cells with tau > 3')
print('shell tau_med P M P-M | ratio p10 p50 p90 | corr slope | share(tau>3) P3 M3 P3-M3')
for i in range(228,264,2): print(i,f'{m[2,i]:.3g} {m[0,i]:.3f}({s[0,i]:.3f}) {m[1,i]:.3f}({s[1,i]:.3f}) {m[0,i]-m[1,i]:+.3f} | {m[3,i]:.2f} {m[4,i]:.2f} {m[5,i]:.2f} | {m[6,i]:.2f} {m[7,i]:.2f} | {m[8,i]:.2f} {m[9,i]:.3f} {m[10,i]:.3f} {m[9,i]-m[10,i]:+.3f}')
