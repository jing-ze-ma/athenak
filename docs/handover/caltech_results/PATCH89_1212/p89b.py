import numpy as np,sys,glob,re
sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
z=np.load('/resnick/scratch/jingze/flipcells_1212/fc.npz'); cells=z['cells']; c=2.99792458e10
P=[i for i,(k,j,s) in enumerate(cells) if 50<=k<=53 and 244<=j<=254 and 300<=s<=315]
print('patch flip cells in fc.npz (any arm):',len(P))
for tag in ('start','FS_120','FSnc_120' if 's_FSnc_120_E' in z else 'FSC1_120'):
    E=z['s_%s_E'%tag][P,1,1,2].astype(float); F=np.sqrt(sum(z['s_%s_F%s'%(tag,x)][P,1,1,2].astype(float)**2 for x in 'rtp')); tr=z['s_%s_tr'%tag][P,1,1,2]; vr=z['s_%s_vr'%tag][P,1,1,2]
    f=F/(c*E); print('%-9s |F|/cE: min %.4f med %.4f max %.4f; >0.99: %d of %d; tau_r: med %.3g max %.3g; <0.1: %d; both: %d; E med %.3g; v_r med %.3g'%(tag,f.min(),np.median(f),f.max(),(f>.99).sum(),len(P),np.median(tr),tr.max(),(tr<.1).sum(),((f>.99)&(tr<.1)).sum(),np.median(E),np.median(vr)))
cy=lambda p:int(re.search(rb'cycle=\s*(\d+)',open(p,'rb').read(4096))[1])
R='/resnick/scratch/jingze/flipbis_1212/runs/'
def E(a,n):
    for p in glob.glob(R+a+'/bin/*.vet_e.*.bin'):
        if cy(p)==32253+n: return vett.read_bin(p)['vet_e'].astype(float)
for n in (16,20,24,30):
    a,b=E('FS',n),E('FSnc',n); sl=(slice(50,54),slice(244,255),slice(300,316)); d=(a[sl]-b[sl])/b[sl]; dall=np.abs(a-b)/np.abs(b)
    print('cycle %d: patch (FS - FSnc)/FSnc E: max |rel| %.3e, median %.3e; whole domain max %.3e, shells<160 max %.3e'%(n,np.abs(d).max(),np.median(np.abs(d)),dall.max(),dall[...,:160].max()))
