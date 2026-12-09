import numpy as np,sys,os
R='/resnick/groups/carnegie_poc/jingze/'
def rd(p): 
    L=[l.split() for l in open(R+p) if l[0]!='#']; n=max(map(len,L)); a=np.array([l for l in L if len(l)==n],float)
    # drop overwritten overlap
    keep=np.ones(len(a),bool); m=np.inf
    for i in range(len(a)-1,-1,-1):
        if a[i,0]>=m: keep[i]=False
        else: m=a[i,0]
    return a[keep]
def join(ps):
    a=rd(ps[0])
    for p in ps[1:]:
        b=rd(p); a=np.vstack([a[a[:,0]<b[0,0]],b])
    return a
runs={
'm35mms':dict(C3_Ctrunk=['prodc_1207/m35mms/m35mms.hydro.hst','prodc_1207/m35mms/ctrunk_scratch_1208/m35mms.hydro.hst'],
 c1_lumr=['prod_c1_1124/m35mms/m35mms.hydro.hst','lumr_1130/m35mms/m35mms.hydro.hst'],
 facechiF0=['facechi_1201/F0/m35mms.hydro.hst'],facechiF1=['facechi_1201/F1/m35mms.hydro.hst'],
 rc3=['prod_rc3_1124/m35mms/m35mms.hydro.hst'],ia11_122=['prod_ia11_1123/m35mms/m35mms.hydro.hst','prod_ia122_1123/m35mms/m35mms.hydro.hst'],
 fresh1121b=['prod_fresh_1121b/m35mms/m35mms.hydro.hst'],f1k=['prod_fresh_1121b/i1_m35mms_f1k/m35mms.hydro.hst'],ringR0=['m35ring_1126/R0/m35mms.hydro.hst'],ringR7c=['m35ring_1126/R7c/m35mms.hydro.hst'],hllW1=['hllres_1127/W1/m35mms.hydro.hst'],W1R2=['hllres_1127/W1R2/m35mms.hydro.hst']),
'm35zams':dict(C3=['prodc_1207/m35zams/m35zams.hydro.hst'],c1_lumr=['prod_c1_1124/m35zams/m35zams.hydro.hst','lumr_1130/m35zams/m35zams.hydro.hst']),
't9l62':dict(C3=['prodc_1207/t9l62/t9l62.hydro.hst'],c4=['prod_c4_1124/t9l62/t9l62.hydro.hst'],mlt=['prod_mlt_1125/t9mlt/t9l62.hydro.hst','wbptot_1129/long/t9mlt/F/t9l62.hydro.hst'],mltZ=['wbptot_1129/long/t9mlt/Z/t9l62.hydro.hst']),
'bsg':dict(c1_F=['prod_c1_1124/bsg/bsg3d.hydro.hst','wbptot_1129/long/bsg/F/bsg3d.hydro.hst'],Z=['wbptot_1129/long/bsg/Z/bsg3d.hydro.hst'],rc3=['prod_rc3_1124/bsg/bsg3d.hydro.hst'],ia11=['prod_ia11_1123/bsg/bsg3d.hydro.hst'],reh228=['rcgpu_1208/reh_228/bsg/bsg3d.hydro.hst']),
}
out=R.replace('groups/carnegie_poc/jingze/','scratch/jingze/basegrow_1209/')
D={'m35mms':4e4,'m35zams':4e4,'t9l62':1e5,'bsg':2.5e5}
store={}
for s in runs:
    bw=D[s]; T={}
    for n,ps in runs[s].items():
        a=join(ps); store[s+'__'+n]=a[::max(1,len(a)//8000)]
        b=(a[:,0]//bw).astype(int)
        T[n]={k:a[b==k][:,7:10].mean(0) for k in np.unique(b)}
    for c,l in((0,'KE_r'),(None,'KE_th+KE_ph')):
        print('\n##',s,l,'mean per bin of',bw,'s'); ks=sorted(set().union(*T.values()))
        L=['t_mid '+' '.join(f'{n:>10s}' for n in T)]
        for k in ks: L.append(f'{(k+.5)*bw:.3g} '+' '.join(f'{(T[n][k][0] if c==0 else T[n][k][1:].sum()):10.3e}' if k in T[n] else '         -' for n in T))
        print('\n'.join(L)); open(out+f'out/hst_{s}_{"KEr" if c==0 else "KElat"}.txt','w').write(f'# {s} {l} (erg, wedge total), mean per time bin of {bw} s\n'+'\n'.join(L)+'\n')
np.savez(out+'hst.npz',**store)
