import sys,numpy as np
sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
for k in (335,400,480):
    f=f'/resnick/scratch/jingze/prodc_1207/m35mms/bin/m35mms.hydro_w.{k:05d}.bin'; d=vett.read_bin(f)
    if k==335: print([x for x in d if not x.startswith('_')][:14])
    rho=d['dens']; v=d['velx']; nth=rho.shape[1]; hd=open(f,'rb').read(80000).decode('latin1')
    g=lambda q:[float(l.split('=')[1].split('#')[0]) for l in hd.split('\n') if l.split('=')[0].strip()==q][0]
    th=np.linspace(g('x2min'),g('x2max'),nth+1); w=(np.cos(th[:-1])-np.cos(th[1:]))[None,:,None]; dr=np.diff(d['_x1f']**3)/3*2*np.pi/rho.shape[0]
    m=rho*w*dr; ke=0.5*m*v**2; K=ke.sum((0,1)); M=m.sum((0,1)); vb=(m*v).sum((0,1))/M; vr=np.sqrt(2*K/M); r=d['_x1v']; c=np.cumsum(K)/K.sum()
    i=[int(np.searchsorted(c,q)) for q in(.05,.5,.95)]; print('dump',k,'t',d['time'],'KE1',f'{K.sum():.3e}','r at 5/50/95 % of KE1',[f'{r[j]:.3e}' for j in i],'i',i,'domain r',f'{r[0]:.3e} {r[-1]:.3e}')
    j=i[1]; print('  share of KE1 in the shell-mean velocity',f'{(0.5*M*vb**2).sum()/K.sum():.3f}','| at median shell: v_rms',f'{vr[j]:.3e}','v_mean',f'{vb[j]:.3e}'); 
    x=(rho*v)[:,:,j]; ph=np.arange(x.shape[0])*2*np.pi/x.shape[0]; F=np.abs(np.fft.rfft((x*w[0,:,0]).sum(1)))[:5]; tm=x.mean(0); print('  |rho v_r| phi modes m=0..4',[f'{q:.2e}' for q in F],'theta profile (8 bins)',[f'{q:.2e}' for q in tm.reshape(8,-1).mean(1)])
