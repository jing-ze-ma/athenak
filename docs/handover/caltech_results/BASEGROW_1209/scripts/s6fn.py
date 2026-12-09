from c6 import *
import sys
CF={'t9':dict(W=[('A1 <0.2%',8.5e5,1.14e6),('A2 <1%',1.14e6,1.43e6),('B 10-50%',1.81e6,2.14e6),('C >50%',2.14e6,2.683e6)],rc=2.35e12,deep=(1.69e12,2.2e12),mid=(2.25e12,2.6e12),cz=(2.65e12,4.2e12),pre=(8.5e5,1.43e6),blk=1.45e5,tt=5.8e4),
't9mlt':dict(W=[('A1 <0.2%',7.5e5,1.1e6),('A2 <1%',1.1e6,1.49e6),('B 10-50%',1.88e6,2.14e6),('C >50%',2.14e6,2.78e6),('D decaying',3.2e6,3.63e6)],rc=2.35e12,deep=(1.69e12,2.2e12),mid=(2.25e12,2.6e12),cz=(2.65e12,3.6e12),pre=(7.5e5,1.49e6),blk=1.85e5,tt=5e4),
'mmO':dict(W=[('A1 <0.01%',1.5e5,3.7e5),('A2 <1%',3.7e5,6.0e5),('B 10-50%',7.5e5,8.25e5),('C >50%',8.25e5,9.2e5),('D after',1.0e6,1.21e6)],rc=8.4e11,deep=(6.75e11,7.7e11),mid=(7.8e11,8.6e11),cz=(8.75e11,9.2e11),pre=(1.5e5,6.0e5),blk=7.5e4,tt=6.2e3),
'mmC':dict(W=[('A1 <0.01%',1.5e5,3.7e5),('A2 <1%',3.7e5,6.0e5),('B 10-50%',7.5e5,8.645e5)],rc=8.4e11,deep=(6.75e11,7.7e11),mid=(7.8e11,8.6e11),cz=(8.75e11,9.2e11),pre=(1.5e5,6.0e5),blk=7.5e4,tt=6.2e3),
'zams':dict(W=[('A1',1.5e5,3.7e5),('A2',3.7e5,6.0e5),('B',7.5e5,8.25e5),('C',8.25e5,9.2e5),('D',1.0e6,1.21e6)],rc=5.2e11,deep=(4.73e11,5.1e11),mid=(5.15e11,5.3e11),cz=(5.36e11,5.47e11),pre=(1.5e5,6.0e5),blk=7.5e4,tt=1e3)}
def scal(D,H,q,h,c):
    r=D['xv']; m=lambda k:D[k][q].mean(0); Fe=m('Fenth'); v=np.sqrt(2*m('ker')/m('rho')); up=r>c['rc']; cz=(r>c['cz'][0])&(r<c['cz'][1]); i=np.flatnonzero(cz)[np.argmax(v[cz])]; ie=np.flatnonzero(cz)[np.argmax(Fe[cz])]
    def cross(y,i0,s): # highest r<r[i0] where y passes below s
        j=i0
        while j>0 and y[j]>s: j-=1
        return r[j]+(r[j+1]-r[j])*(s-y[j])/(y[j+1]-y[j])
    N=np.convolve(m('N2'),np.ones(5)/5,'same'); k=np.flatnonzero(cz&(N<0)); j=k[0] if len(k) else 1; lo=(r>c['rc'])&(r<r[ie]); P=D['ph'][q]; s=P[:,8:].mean(0); kk=np.arange(len(s))+.5
    return {'CZ: v_r rms max [cm/s]':v[i],'CZ: enthalpy flux max / F':Fe[ie],'CZ: KE flux min / F':m('Fke')[cz].min(),'CZ: lower edge N2=0 [cm]':cross(-N,j,0.) if len(k) else np.nan,'CZ: lower edge F_enth=0 [cm]':cross(Fe,ie,0.),'overshoot: r where v_r = 0.1 max [cm]':cross(v,i,.1*v[i]),'overshoot: min F_enth / F':Fe[lo].min() if lo.any() else np.nan,
     'surface: L_top/L_in':np.mean(H['L_top'][h]/H['L_in'][h]),'surface: sd(L_top)/L, detrended':np.std((H['L_top'][h]-np.polyval(np.polyfit(H['t'][h]-H['t'][h][0],H['L_top'][h],1),H['t'][h]-H['t'][h][0]))/H['L_top'][h].mean()),'surface: T_eff [K]':P[:,0].mean(),'surface: R_ph [R_sun]':P[:,2].mean()/6.957e10,'surface: v_r rms at tau=1 [km/s]':P[:,4].mean(),'surface: v_th rms at tau=1 [km/s]':P[:,6].mean(),'surface: v spectrum centroid [cells/wave]':100/((kk*s).sum()/s.sum()),'surface: share of v power < 16 cells':s[6:].sum()/s.sum()}
