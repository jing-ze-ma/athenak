import numpy as np,glob,sys
B='/resnick/scratch/jingze/basegrow_1209/'; out=[]
def P(*x): l=' '.join(map(str,x)); print(l); out.append(l)
def N2(z):
    r=z['xv'];rho=z['rho'];p=z['e']/1.5;T=p/rho;pr=z['par'][4]*T**4/3;Pt=p+pr;b=p/Pt;G1=b+(4-3*b)**2*(2/3)/(b+8*(1-b));d=lambda q:np.gradient(np.log(q),r); return -np.gradient(Pt,r)/rho*(d(Pt)/G1-d(rho)),T*z['par'][5]
def band(z,q,lo,hi): # lo..hi in cells; bins of 0.01 cycles/cell
    a,b=int(round(100/hi)),int(round(100/lo)); s=z[q][:,a:b]; return s.sum((1,2)),s[:,:,[0,5]].sum((1,2))
L={'zams':[('below',4.73e11,5.2e11),('near CZ',5.2e11,5.33e11)],'bsg':[('below',1.39e12,2.15e12),('between',3.05e12,3.45e12)],'t9':[('below',1.69e12,2.2e12)],'t9mlt':[('below',1.69e12,2.2e12)],'mm':[('below',6.75e11,7.8e11)]}
bands=((5,8),(8,16),(16,33))
for tag in sys.argv[2:]:
    s=tag.split('_')[0]; fs=sorted(glob.glob(B+f'red5/{tag}_[0-9]*.npz')); st=max(1,len(fs)//int(sys.argv[1]))
    for nm,r0,r1 in L[s]:
        P(f'== {tag} layer {nm} {r0:.2e}-{r1:.2e} | per band (cells per wave): aligned v_r rms max [cm/s], axis share there, r, aligned flux/F max | all waves: flux/F max, N2 min..max in layer')
        for f in fs[::st]+([fs[-1]] if (len(fs)-1)%st else []):
            z=dict(np.load(f)); I=z['I']; r=z['xv'][I]; q=(r>=r0)&(r<=r1); n2,_=N2(z); n2=n2[I][q]; F=z['par'][6]*(z['xf'][0]/r[q])**2; l=[]
            for a,b in bands:
                t,al=[x[q] for x in band(z,'S',a,b)]; _,Q=band(z,'Q',a,b); Q=Q[q]/F; i=al.argmax(); j=abs(Q).argmax(); l.append(f'{a}-{b}: {al[i]**.5:.1e} {al[i]/max(t[i],1e-99):.2f} @{r[q][i]:.2e} F {Q[j]:+.1e}')
            QA=z['Q'].sum((1,2))[q]/F; P(f"  {z['t']:.2e}",' | '.join(l),f'| F {QA[abs(QA).argmax()]:+.1e} N2 {n2.min():+.1e}..{n2.max():+.1e}')
open(B+f'out/layers_{sys.argv[2].split("_")[0]}.txt','w').write('\n'.join(out)+'\n')
