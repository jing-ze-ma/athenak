import numpy as np
def N2(z):
    r=z['xv'];rho=z['rho'];p=z['e']/1.5;T=p/rho;pr=z['par'][4]*T**4/3;Pt=p+pr;b=p/Pt;G1=b+(4-3*b)**2*(2/3)/(b+8*(1-b));d=lambda q:np.gradient(np.log(q),r); return -np.gradient(Pt,r)/rho*(d(Pt)/G1-d(rho)),T*z['par'][5]
