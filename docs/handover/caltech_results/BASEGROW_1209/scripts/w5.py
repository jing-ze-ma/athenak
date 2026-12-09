# v_r, rho, T in the band for the m35mms resolution / solver runs, with the float32 floor
import numpy as np,glob
out=[]
def P(*x): l=' '.join(map(str,x)); print(l); out.append(l)
P('# m35mms half wedges, layer 6.80e11-7.40e11 cm, radial median; kh = waves per 0.349 rad; aligned (15 deg) band rms: v_r [cm/s], rho`/rho, T`/T; floor = float32 rounding noise expected in that band')
for tag,nl in(('mm_W05',128),('mm_W1',256),('mm_W1E',256),('mm_W2',512)):
    for nm,k0,k1 in (('same physical wave, kh 18-28',18,28.1),('8-16 cells per wave',nl/16,nl/8),('16-40 cells',nl/40,nl/16)):
        a,b=int(round(100*k0/nl)),max(int(round(100*k0/nl))+1,int(round(100*k1/nl))); P(f'== {tag} cells per 0.349 rad {nl}, {nm}: bins {a}-{b} = {100/b:.0f}-{100/max(a,1):.0f} cells'); T=[];V=[]
        for f in sorted(glob.glob(f'red5/{tag}_[0-9]*.npz')):
            z=np.load(f); r=z['xv'][z['I']]; q=(r>6.8e11)&(r<7.4e11); al=lambda n:np.sqrt(np.median(z[n][q][:,a:b][:,:,[0,5]].sum((1,2)))); tot=np.median(z['S'][q][:,a:b].sum((1,2))); m=z['cnt'][a:b][:,[0,5]].sum(); n=z['cnt'].sum(); fl=2.4e-8*np.sqrt(m/n)
            T.append(float(z['t'])); V.append((al('S'),al('Sr'),al('ST'),al('S')**2/max(tot,1e-99),fl))
        T=np.array(T);V=np.array(V)
        for t in (5e4,1e5,1.5e5,2e5,2.6e5,3.4e5):
            i=abs(T-t).argmin()
            if abs(T[i]-t)<8e3: P(f'   t {T[i]:.2e} v_r {V[i,0]:.1e} axis share {V[i,3]:.2f} rho {V[i,1]:.1e} T {V[i,2]:.1e} (floor rho {V[i,4]:.1e} T {1.4*V[i,4]:.1e})')
        for w in((1.1e5,1.9e5),(1.9e5,2.65e5),(2.65e5,3.5e5)):
            q=(T>w[0])&(T<w[1])
            if q.sum()>4: P(f'   amplitude growth {w[0]:.2e}-{w[1]:.2e}: v_r {np.polyfit(T[q],np.log(V[q,0]),1)[0]:+.1e} rho {np.polyfit(T[q],np.log(V[q,1]),1)[0]:+.1e} T {np.polyfit(T[q],np.log(V[q,2]),1)[0]:+.1e} /s')
open('out/W1E_W2_rho_T.txt','w').write('\n'.join(out)+'\n')
