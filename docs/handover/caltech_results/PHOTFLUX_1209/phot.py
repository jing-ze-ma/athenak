import sys,os,types,numpy as np
sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
sys.modules.setdefault('h5py',types.ModuleType('h5py')); J='/resnick/groups/carnegie_poc/jingze/'; sys.path.insert(0,J+'docfig_1125'); import importlib.util as iu
sp=iu.spec_from_file_location('p1',J+'docfig_1125/p1.py'); p1=iu.module_from_spec(sp); sp.loader.exec_module(p1); T=p1.table(p1.T2); SIG=p1.SIG
C='/resnick/scratch/jingze/prodc_1207/m35mms/bin/m35mms'; G=J+'prodc_1207/m35mms/bin/m35mms'; O=J+'prod_c1_1124/m35mms/bin/m35mms'
def tau1(g,r,dr):
    rho=g['dens'].astype(float); t=(2/3.)*g['eint']/rho*0.6215*p1.MU_K; kr=p1.kap(T,rho,t)*rho; d=kr*dr; tau=np.cumsum(d[...,::-1],-1)[...,::-1]-.5*d; return tau,kr
for nm,P,ns in(('old trunk',O,(5,8,11,14,17)),('C3',G,(3,4,5,6,7)),('C trunk',C,(13,14,16,18,19))):
    acc={}; te={}; LL=[];RR=[]
    for n in ns:
        k=24*n; x=vett.read_bin(f'{P}.vet.{k:05d}.bin'); g=vett.read_bin(f'{P}.hydro_w.{k:05d}.bin'); fc=vett.read_bin(f'{P}.vet_face.{n:05d}.bin')
        if fc['cycle']!=x['cycle']: print(nm,n,'cycle mismatch',fc['cycle'],x['cycle'])
        r,rf=x['_x1v'],x['_x1f']; dr=np.diff(rf); n3,n2=g['dens'].shape[:2]; th=np.linspace(1.39626340159546358,1.74532925199432953,n2+1); w=(np.cos(th[:-1])-np.cos(th[1:]))[None,:,None]*0.3490658503988659/n3; S=lambda q,rr:(q.astype(float)*w).sum((0,1))*rr**2
        E,v=x['vet_e'].astype(float),g['velx'].astype(float); tau,kr=tau1(g,r,dr); L=S(x['vet_f1'],r)[320:334].mean(); ad=4/3*E*v; LL.append(L)
        q=dict(cell_f1=S(x['vet_f1'],r),face_fx1_plus_adv=S(fc['vet_fx1'],rf[:-1])+np.interp(rf[:-1],r,S(ad,r)),force=((kr*(x['vet_f1']-ad)*w).sum((0,1))/(kr*w).sum((0,1))*r**2*w.sum()*n3)/1.0)
        if 'vet_phi1' in x: q['cell_phi1']=S(x['vet_phi1'],r); q['cell_phi1_plus_adv']=S(x['vet_phi1']+ad,r); q['face_ex1_plus_adv']=S(fc['vet_ex1'],rf[:-1])+np.interp(rf[:-1],r,S(ad,r))
        for a,b in q.items(): acc.setdefault(a,[]).append(b/L)
        acc.setdefault('tau_med',[]).append(np.median(tau,(0,1)))
        ab=tau<1; kk=np.argmax(~ab[...,::-1],-1); ib=np.clip(len(r)-1-kk,0,len(r)-2); gg=lambda a,i:np.take_along_axis(a,i[...,None],-1)[...,0]; W=np.clip((gg(tau,ib)-1)/np.maximum(gg(tau,ib)-gg(tau,ib+1),1e-30),0,1); at=lambda a:gg(a,ib)+(gg(a,ib+1)-gg(a,ib))*W
        RR.append(np.median(r[ib]+(r[ib+1]-r[ib])*W)); F=dict(f1=x['vet_f1']-ad)
        if 'vet_phi1' in x: F['phi1']=x['vet_phi1'].astype(float); F['phi1_minus_adv']=x['vet_phi1']-ad
        for a,b in F.items(): z=at(b); te.setdefault(a,[]).append(((np.maximum(np.median(z),0)/SIG)**.25,(z.mean()/SIG)**.25))
    print('##',nm,'dumps',ns); ks=list(acc); A={a:(np.mean(b,0),np.std(b,0)) for a,b in acc.items()}; print('shell r tau | '+' | '.join(a for a in ks if a!='tau_med'))
    for i in list(range(228,240,4))+list(range(240,264,2))+[270,290,320]: print(i,f'{r[i]:.4e} {A["tau_med"][0][i]:.2e} | '+' | '.join(f'{A[a][0][i]:.3f}+-{A[a][1][i]:.3f}' for a in ks if a!='tau_med'))
    om=w.sum()*n3; Tl=[(l/om/R**2/SIG)**.25 for l,R in zip(LL,RR)]; print('T_eff from L and R_ph',f'{np.mean(Tl):.0f} +- {np.std(Tl):.0f}','R_ph/Rsun',f'{np.mean(RR)/6.957e10:.3f}','L wedge',f'{np.mean(LL):.4e}','| tau=1 columns (median, from mean flux):',{a:(round(np.mean([z[0] for z in b])),round(np.mean([z[1] for z in b]))) for a,b in te.items()})
