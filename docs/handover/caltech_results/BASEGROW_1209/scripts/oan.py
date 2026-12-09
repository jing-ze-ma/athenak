import numpy as np,glob,sys
B='/resnick/scratch/jingze/basegrow_1209/red4/'
GM={'zams':4.6449357021e27,'bsg':2.62502e27,'bsgF':2.62502e27,'t9':7.4033817458e27,'t9mlt':7.4033817458e27,'t9mltF':7.4033817458e27}
def n2(z,AR):
    r=z['xv'];rho=z['rho'];p=z['e']/1.5;T=p/rho;pr=AR*T**4/3;P=p+pr;b=p/P;G1=b+(4-3*b)**2*(2/3)/(b+8*(1-b));d=lambda q:np.gradient(np.log(q),r); return -np.gradient(P,r)/rho*(d(P)/G1-d(rho)),b,T*z['par'][5]
edges=[(0,2),(2,4),(4,6),(6,9),(9,13),(13,20),(20,50)]
if __name__=='__main__':
    for tg,ts,rs in eval(sys.argv[1]):
        fs=sorted(glob.glob(B+tg+'_*.npz')); tt=np.array([float(np.load(f)['t']) for f in fs]); print('#####',tg,'bands in cycles/cell x100:',edges,'(wavelength cells: >50, 25-50, 17-25, 11-17, 8-11, 5-8, <5); value = v_r rms [cm/s] , a = share within 15 deg of the axes')
        for t in ts:
            z=np.load(fs[abs(tt-t).argmin()]); N2,b,T=n2(z,z['par'][4]); I=z['I']; S=z['S']; iso=z['cnt'][:, [0,5]].sum(1)/np.maximum(z['cnt'].sum(1),1); print(f" t={float(z['t']):.3e}")
            for r in rs:
                q=abs(z['xv'][I]-r).argmin(); i=I[q]; s=S[q]; L=[]
                for a,c in edges: e=s[a:c].sum(); L.append(f'{e**.5:.1e} a{s[a:c][:,[0,5]].sum()/max(e,1e-99):.2f}')
                print(f"   r={z['xv'][i]:.3e} T={T[i]:.1e} beta={b[i]:.2f} N2={np.median(N2[max(0,i-2):i+3]):+.1e} |",' | '.join(L))
