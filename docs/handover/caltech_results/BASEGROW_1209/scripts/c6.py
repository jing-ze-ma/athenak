import numpy as np,glob,os
B='/resnick/scratch/jingze/basegrow_1209/'
OM={'t9':np.pi*(2*np.cos(np.pi/4)),'t9mlt':np.pi*(2*np.cos(np.pi/4)),'mmO':.0*0+0.34906585*(np.cos(1.39626340159546358)-np.cos(1.74532925199432953)),'zams':.064*(np.cos(1.5387520817282807)-np.cos(1.6028405718615124))}; OM['mmC']=OM['mmO']
def load(tag,maps=False):
    c=B+f'cache_{tag}.npz'; fs=sorted(glob.glob(B+f'red6/{tag}_[0-9]*.npz'))
    L=[np.load(f) for f in fs]; t=np.array([float(z['t']) for z in L]); o=np.argsort(t); k=[q for q in L[0].files if q not in('pv','pvt','pte','pr','t','cyc','xf','xv','par')]; D={q:np.array([L[i][q] for i in o]) for q in k}; D['t']=t[o]; D['xf']=L[0]['xf'];D['xv']=L[0]['xv'];D['par']=L[0]['par']
    ph=[]
    for i in o:
        z=L[i]; v,te,r=z['pv'],z['pte'],z['pr']; n=np.isfinite(te); vv=np.where(np.isfinite(v),v,np.nanmean(v)); f=np.abs(np.fft.fft2(vv-vv.mean())/vv.size)**2; kc=np.hypot(np.fft.fftfreq(v.shape[0])[:,None],np.fft.fftfreq(v.shape[1])[None]); s=np.bincount((kc*100).astype(int).ravel(),f.ravel(),minlength=71)
        ph.append(np.r_[np.nanmedian(te),np.nanstd(te),np.nanmedian(r),np.nanstd(r),np.nanstd(v),np.nanmean(v),np.nanstd(z['pvt']),(~n).mean(),s])
    D['ph']=np.array(ph); r=D['xv']; V=np.diff(D['xf']**3)/3; D['V']=V; F0=D['par'][6]*(D['xf'][0]/r)**2; D['F0']=F0
    D['Fenth']=(D['Hv']-D['mr']/D['rho']*D['H'])/F0; D['Frad']=(D['F']-4/3*D['Ev'])/F0; D['Fke']=D['Fk']/F0; D['Fmean']=D['mr']/D['rho']*D['H']/F0
    P=D['p']+D['E']/3; b=D['p']/P; G1=b+(4-3*b)**2*(2/3)/(b+8*(1-b)); dl=lambda q:np.gradient(np.log(q),r,axis=1); D['P']=P; D['N2']=-np.gradient(P,r,axis=1)/D['rho']*(dl(P)/G1-dl(D['rho'])); D['Hp']=-1/dl(P); D['u']=1.5*D['p']+D['E']
    I=D['Qal'].shape[1]; D['share']=(D['Qal']/F0[:I]).max(1); D['rshare']=r[:I][(D['Qal']/F0[:I]).argmax(1)]
    return D
def hst(star):
    G='/resnick/groups/carnegie_poc/jingze/'; M=dict(t9=['prod_c4_1124/t9l62/t9l62'],t9mlt=['prod_mlt_1125/t9mlt/t9l62','wbptot_1129/long/t9mlt/F/t9l62'],mmO=['prod_c1_1124/m35mms/m35mms','lumr_1130/m35mms/m35mms'],zams=['prod_c1_1124/m35zams/m35zams','lumr_1130/m35zams/m35zams'],mmC=['prodc_1207/m35mms/m35mms','prodc_1207/m35mms/ctrunk_scratch_1208/m35mms'])
    T=[];V={q:[] for q in('L_bot','L_mid','L_int','L_top','L_in','Etot','E_rad','e_gas','M_tot')}
    for p in M[star]:
        ls=open(G+p+'.user.hst').readlines(); h=[l for l in ls if '[1]=time' in l][0]; c=[x.split('=')[1] for x in h[1:].split()]; a=np.array([l.split() for l in ls if l[0]!='#' and len(l.split())==len(c)],float)
        if T: n=T[0]<a[0,0]; T[0]=T[0][n]; [V[q].__setitem__(0,V[q][0][n]) for q in V]
        T=[np.r_[T[0],a[:,0]]] if T else [a[:,0]]
        for q in V: V[q]=[np.r_[V[q][0],a[:,c.index(q)]]] if V[q] else [a[:,c.index(q)]]
    t=T[0]; o=np.r_[True,np.diff(np.maximum.accumulate(t))>0]; return dict(t=t[o],**{q:V[q][0][o] for q in V})
