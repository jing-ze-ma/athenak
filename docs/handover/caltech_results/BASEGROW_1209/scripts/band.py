import numpy as np,glob
B='/resnick/scratch/jingze/basegrow_1209/red2/'
def run(tags):
    fs={}
    for tg in tags:
        for f in glob.glob(B+tg+'/*.npz'): fs[int(f[-9:-4])]=f
    T=[];R=[]
    for k in sorted(fs):
        if k%8: continue
        z=np.load(fs[k]); P=z['Pvr']; rho=z['rho'][::4]; xf=z['xf']; V=np.diff(xf**3)/3*.34906585*2*np.sin(.17453293); Vs=V.reshape(-1,4).sum(1); w=.5*rho*Vs*0.349/0.349
        K=lambda a,b,l,h:(P[l:h,a:b+1].sum(1)*w[l:h]).sum()
        T.append((float(z['t']),K(20,27,0,30),K(1,4,0,30),K(40,55,0,30),K(1,181,0,30),K(1,181,30,84),P[9][20:28].sum()**.5,P[9][1:].sum()**.5)+tuple(z[f'g_{v}'][0,0,36] .real if 0 else 0 for v in()))
    return np.array(T)
a=run(['C0','C']);b=run(['O']); np.savez('/resnick/scratch/jingze/basegrow_1209/band.npz',a=a,b=b)
hd='t KEr_base(kh20-27) (kh1-4) (kh40-55) (all kh) KEr_above7.87e11 vr_rms(kh20-27,r7.09e11) vr_rms(all)'
L=['# base = r < 7.87e11 cm (i<120); KE in erg (wedge); kh in waves per wedge (0.349 rad)','# C run: '+hd+' || old run: same']
bd={round(x[0]/14400):x for x in b}; ad={round(x[0]/14400):x for x in a}
for n in sorted(set(ad)|set(bd)): L.append(' '.join(' '.join(f'{v:.2e}' for v in D[n]) if n in D else '- '*8 for D in(ad,)) + ' || '+(' '.join(f'{v:.2e}' for v in bd[n]) if n in bd else '-'))
print('\n'.join(L)); open('/resnick/scratch/jingze/basegrow_1209/out/band_growth.txt','w').write('\n'.join(L)+'\n')
for nm,x in(('C',a),('old',b)):
    for lo,hi in((1.1e5,1.9e5),(1.9e5,3e5),(3e5,4.2e5),(4.2e5,5.2e5),(5.2e5,6.2e5),(6.2e5,7.2e5),(7.2e5,8e5),(9.5e5,1.05e6)):
        q=(x[:,0]>lo)&(x[:,0]<hi)
        if q.sum()>3: print(nm,f'{lo:.2e}-{hi:.2e} KE growth rate kh20-27: {np.polyfit(x[q,0],np.log(x[q,1]),1)[0]:+.2e} /s  => amplitude rate {np.polyfit(x[q,0],np.log(x[q,1]),1)[0]/2:+.2e}')
