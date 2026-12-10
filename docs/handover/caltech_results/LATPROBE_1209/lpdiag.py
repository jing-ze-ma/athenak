import sys,numpy as np; sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett, lat_chi as lc
P='/resnick/scratch/jingze/cand4_1209/runs/lp_on/bin/m35mms'; x=vett.read_bin(P+'.vet.00441.bin'); d=lc.header_deck(P+'.hydro_w.00441.bin',vett); c=float(d['rad_vet']['c_light']); q=1/(c*c*3.513747); dr=np.diff(x['_x1f']); rms=lambda z:np.sqrt(np.mean(z*z))
print('shell comp | w=0: rms err/rms F | 0<w<1: n err | w=1: n err || uncut cells only (|F|<.999cE): err || after removing ring mean over phi: err || sensitivity: h')
for i in(246,250,254,258,262,266):
    v={k[4:]:x[k][...,i].astype(float) for k in x if k.startswith('vet_')}; w=.5*(v['w1m']+v['w1p']); F3=np.sqrt(v['f1']**2+v['f2']**2+v['f3']**2)/(c*v['e']); print(i,'|F|/cE max %.6f, cells > .999: %d'%(F3.max(),(F3>.999).sum()),'es/e-1 rms %.2e'%rms(v['es']/v['e']-1))
    for n in'123':
        tg=c*v['es']*v['g'+n]; chi=v['chi']; ws=w/np.where(w<1,dr[i]*c*(1-w),1.); f=np.where(w<1,(v['s'+n]-(1-w)*v['dv'+n]+(w*chi/c+ws)*tg)/(q+chi/c+ws),tg); e=f-v['f'+n]; R=rms(v['f'+n]); S=[w==0,(w>0)&(w<1),w==1]; un=F3<.999; er=e-e.mean(0,keepdims=True); g=lambda m:(int(m.sum()),float('%.2e'%(rms(e[m])/R)) if m.any() else None)
        rg=lambda m:float('%.2e'%(rms(er[m])/R)) if m.any() else None; print('   F'+n,[g(m) for m in S],'| uncut',g(un&(w>0)),'| ring-mean off',rg(w>0),'| share of cells exact to 1e-6:',float(((abs(e)<1e-6*R)&(w>0)).sum()/max((w>0).sum(),1)),'| corr(e,w>0: tg-F)',round(float(np.corrcoef(e[w>0],(tg-v['f'+n])[w>0])[0,1]),3))
