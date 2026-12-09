import numpy as np,glob
from oan import n2
B='/resnick/scratch/jingze/basegrow_1209/'; h=np.load(B+'hst.npz'); out=[]
def P(*x): l=' '.join(map(str,x)); print(l); out.append(l)
def series(tags,rmax,a,c):
    R=[]
    for tg in tags:
        for f in sorted(glob.glob(B+f'red4/{tg}_*.npz')):
            z=np.load(f); xf=z['xf']; I=z['I']; st=I[1]-I[0]; n=len(xf)-1; om=(np.cos(z['par'][0])-np.cos(z['par'][1]))*(z['par'][3]-z['par'][2]); V=np.array([(xf[min(i+st,n)]**3-xf[i]**3)/3 for i in I])*om; q=z['xv'][I]<rmax; w=(.5*z['rho'][I]*V)[q]; S=z['S'][q]
            e=S[:,a:c]; al=e[:,:,[0,5]].sum((1,2)); R.append((float(z['t']),(w*e.sum((1,2))).sum(),(w*al).sum(),(w*S.sum((1,2))).sum(),np.sqrt(al.max()),z['xv'][I][q][al.argmax()],(S[al.argmax()][a:c][:,[0,5]].sum(1).argmax()+a+.5)/100))
    R=np.array(sorted(R)); return R[np.r_[True,np.diff(R[:,0])>1]]
for nm,tags,rm,a,c,hk in (('t9l62 (c4)',['t9'],2.2e12,7,20,'t9l62__c4'),('t9mlt',['t9mlt','t9mltF'],2.2e12,7,20,'t9l62__mlt'),('bsg',['bsg','bsgF'],2.15e12,4,10,'bsg__c1_F'),('m35zams',['zams'],5.1e11,5,20,'m35zams__c1_lumr')):
    R=series(tags,rm,a,c); H=h[hk]; P(f'== {nm}: r < {rm:.2e}, {a/100}-{c/100} cycles per stored cell (wavelength {100/c:.0f}-{100/a:.0f} cells)'); P(' t | KE_r band | axis share | KE_r all (same r) | KE_r whole run (hst) | aligned v_r rms max [cm/s] at r , peak wavelength [cells]')
    for x in R[::max(1,len(R)//26)]:
        dt=np.median(np.diff(R[:,0])); q=abs(H[:,0]-x[0])<dt/2; P(f'{x[0]:.3e} {x[1]:.2e} {x[2]/max(x[1],1e-99):.2f} {x[3]:.2e} {H[q,7].mean():.2e} {x[4]:.2e} {x[5]:.3e} {1/x[6]:.1f}')
    t=R[:,0]; e=R[:,2]
    for w in ((3.5e5,8e5),(8e5,1.5e6),(1.5e6,2.1e6),(2.1e6,2.7e6),(2.7e6,3.6e6)) if 't9' in nm else ((2e6,4.9e6),(4.9e6,8.9e6)) if nm=='bsg' else ((2e5,8.64e5),(8.64e5,1.21e6)):
        q=(t>w[0])&(t<w[1])
        if q.sum()>3: P(f'   amplitude growth {w[0]:.1e}-{w[1]:.1e}: {np.polyfit(t[q],np.log(e[q]),1)[0]/2:+.2e} /s')
open(B+'out/other_stars_band.txt','w').write('\n'.join(out)+'\n')
