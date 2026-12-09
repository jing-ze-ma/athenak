import numpy as np
a,b=[np.load(f'/resnick/scratch/jingze/basegrow_1209/red6/{t}_00240.npz') for t in('mmO','mmC')]; r=a['xv']; F0=a['par'][6]*(a['xf'][0]/r)**2
for i in range(0,336,1):
    if r[i]>9.1e11 and i%6==0 and r[i]<9.8e11 or i in(50,150): print(f'{r[i]:.3e} F_lab/F0 O {a["F"][i]/F0[i]:.3f} C {b["F"][i]/F0[i]:.3f} | 4/3Ev/F0 {4/3*a["Ev"][i]/F0[i]:+.3f} {4/3*b["Ev"][i]/F0[i]:+.3f} | cE/4F {a["E"][i]*2.998e10/F0[i]:.2f} {b["E"][i]*2.998e10/F0[i]:.2f}')
print('R_ph',np.nanmedian(a['pr']),np.nanmedian(b['pr']),'Te',np.nanmedian(a['pte']),np.nanmedian(b['pte']),'mean F_com^',np.nanmean(a['pte']**4)**.25,np.nanmean(b['pte']**4)**.25)
