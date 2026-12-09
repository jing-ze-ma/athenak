import numpy as np
from lin2 import *
R={}
for nl in (128,256,512):
    for lim in ('vl',1.):
        g=[]
        for kn in (4,6,8,10,12,14,16,18,20,22,23,24,26,28,32,36,40,46):
            if kn>nl/8: continue
            Z=modes2(kn,nlat=nl,lim=lim,n=240)[2]; q=Z[(Z.imag>2e-5)&(Z.imag<1e-3)]; z=q[q.real.argmax()]; g.append((kn,z.real,z.imag))
        R[f'{nl}_{lim}']=np.array(g); print(nl,lim,' '.join(f'{int(a)}:{b:+.1e}/{c:.2e}' for a,b,c in g),flush=True)
np.savez('/resnick/scratch/jingze/basegrow_1209/scan.npz',**R)
