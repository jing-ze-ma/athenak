import numpy as np
for a in('sw2','fsd2','rfsd2'):
    z=np.load(f'/resnick/scratch/jingze/flipcut_1210/E_{a}.npz'); E=z['vet_e_vet_e'].astype(float); x=np.log(E[1:]/E[:-1]); x=x[:,10:17,18:24,18:29]; print(a,'patch k 18-24 j 250-255 i 414-424, largest |step| per cycle 2-40:',' '.join('%.2f'%v for v in np.abs(x).reshape(len(x),-1).max(1)))
