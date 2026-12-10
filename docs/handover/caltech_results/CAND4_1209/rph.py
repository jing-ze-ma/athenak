exec(open('/resnick/scratch/jingze/dev_1209/phot.py').read().split("for nm,P,ns in")[0])
W='/resnick/scratch/jingze/cand4_1209/runs/'
for a in('H','P'):
    for n in(433,436,439):
        x=vett.read_bin(f'{W}{a}_m/bin/m35mms.vet.{n:05d}.bin'); g=vett.read_bin(f'{W}{a}_m/bin/m35mms.hydro_w.{n:05d}.bin'); r=x['_x1v']; tau,_=tau1(g,r,np.diff(x['_x1f'])); ab=tau<1; kk=np.argmax(~ab[...,::-1],-1); ib=np.clip(len(r)-1-kk,0,len(r)-2); gg=lambda q,i:np.take_along_axis(q,i[...,None],-1)[...,0]; w=np.clip((gg(tau,ib)-1)/np.maximum(gg(tau,ib)-gg(tau,ib+1),1e-30),0,1); R=r[ib]+(r[ib+1]-r[ib])*w; p=x['vet_phi1'].astype(float); z=gg(p,ib)+(gg(p,ib+1)-gg(p,ib))*w
        print(a,n,f"t {x['time']:.5e} R_ph/Rsun median {np.median(R)/6.957e10:.4f} mean {R.mean()/6.957e10:.4f} Teff(phi1 at tau=1, median) {(np.median(z)/SIG)**.25:.0f} (mean flux) {(z.mean()/SIG)**.25:.0f}")
