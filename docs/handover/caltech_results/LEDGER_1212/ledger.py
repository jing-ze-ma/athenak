# 09i83: raw L_z ledger per arm and leg from CLEAN LZB lines; leg-1 start = rst 15 header lz_ledger
import numpy as np,os,re,sys
L0=-1.5305008170196956e+45
FB='/resnick/scratch/jingze/flip72_1212/runs/'; KB='/resnick/scratch/jingze/flipbis_1212/runs/'
A=[('F',FB+'F','none'),('T',FB+'T','none'),('Fn',FB+'Fn','none'),('K0',KB+'K0','star'),('K1',KB+'K1','star'),('K2',KB+'K2','none'),('K3',KB+'K3','star'),('K4',KB+'K4','none'),('K5',KB+'K5','star'),('FS',KB+'FS','none'),('FSnc',KB+'FSnc','none'),('FSC1',KB+'FSC1','none')]
if len(sys.argv)>1: A=[a for a in A if a[0] in sys.argv[1:]]
def lzb(d): return np.array([float(m) for m in re.findall(r'^CLEAN LZB cycle \d+ t2s \d+ ledger (\S+)',open(d+'/log',errors='replace').read(),re.M)])
print('%-5s %-5s %-8s %5s %12s %12s %10s %10s %12s %12s %8s'%('arm','lzret','leg','n','d(ledger)','sum|step|','d/Lz_tot','d/B','dLz_tot','d(Lz-led)','net/abs'))
for a,d,lr in A:
    start=L0
    for leg,dd in (('0-120',d),('120-300',d+'L')):
        if not os.path.exists(dd+'/log') or not os.path.exists(dd+'/t9l62.user.hst'): print('%-5s missing %s'%(a,leg)); continue
        x=lzb(dd); h=np.loadtxt(dd+'/t9l62.user.hst',comments='#')
        if len(x)==0: print('%-5s %-8s no CLEAN LZB lines (not printed, not zero)'%(a,leg)); continue
        s=np.concatenate([[start],x]); st=np.diff(s); dl=s[-1]-s[0]
        dt=np.diff(h[:,0]); B=-np.sum((h[1:,26]+h[1:,27])*dt); dLz=h[-1,28]-h[0,28]
        print('%-5s %-5s %-8s %5d %12.4e %12.4e %10.3e %10.3e %12.4e %12.4e %8.3f'%(a,lr,leg,len(x),dl,np.abs(st).sum(),dl/abs(h[0,28]),dl/B,dLz,dLz-dl,dl/np.abs(st).sum()))
        start=x[-1]
