# stab.py LABEL BINDIR TILE: the part of E's change that turns sign from cycle to cycle (rule in XTALK 12-09): y = E(n)/E(n-1) - 1, s = (y(n) - 2 y(n-1) + y(n-2))/4 less its shell mean; a(n) = max |s|
import sys,glob,re,numpy as np
def rd(f):
    b=open(f,'rb'); b.readline(); n=int(b.readline().split(b'=')[-1]); p={}
    for _ in range(n-1): k,v=[x.strip() for x in b.readline().decode().split('=')]; p[k]=v
    b.readline(); b.readline(); h=b.read(int(b.readline().split(b'=')[-1])).decode(); ls,vs=int(p['size of location']),int(p['size of variable']); ca=int(p.get('coordinate arrays','0'))
    g=lambda s,q:int(re.search(r'<%s>(.*?)(?=\n<|\Z)'%s,h,re.S)[1].split('\n'+q)[1].split('=')[1].split()[0].split('#')[0]) if 0 else int(re.search(r'<%s>(?:(?!\n<).)*?\n\s*%s\s*=\s*(\d+)'%(s,q),h,re.S)[1])
    N=[g('mesh','nx%d'%d) for d in (1,2,3)]; o=np.zeros((N[2],N[1],N[0]))
    while True:
        q=b.read(24)
        if len(q)<24: break
        I=np.frombuffer(q,np.int32); L=np.frombuffer(b.read(16),np.int32); b.read(6*ls); m1,m2,m3=I[1]-I[0]+1,I[3]-I[2]+1,I[5]-I[4]+1
        if ca: b.read((2*(m1+m2+m3)+3)*ls)
        d=np.frombuffer(b.read(int(m1)*int(m2)*int(m3)*vs),'f%d'%vs).reshape(m3,m2,m1); o[L[2]*m3:(L[2]+1)*m3,L[1]*m2:(L[1]+1)*m2,L[0]*m1:(L[0]+1)*m1]=d
    return o
lab,D,T=sys.argv[1],sys.argv[2],int(sys.argv[3]); F=sorted(glob.glob(D+'/*.vet_e.*.bin')); E=[]; Y=[]; A=[]; R=[]
for n,f in enumerate(F):
    E=(E+[rd(f)])[-2:]
    if n: Y=(Y+[E[1]/E[0]-1])[-3:]
    if len(Y)==3:
        s=(Y[2]-2*Y[1]+Y[0])/4; s-=s.mean((0,1)); a=np.abs(s); k,j,i=np.unravel_index(a.argmax(),a.shape); kk,jj=np.indices(a.shape[:2])
        c=((np.minimum(kk%T,T-1-kk%T)<2)&(np.minimum(jj%T,T-1-jj%T)<2)); A.append(a[k,j,i]); R.append((n,a[k,j,i],k,j,i,a[c].max(),a[~c].max(),a[:,:,i].argmax() if 0 else np.sign(s[k,j,i])))
print('== %s  dumps %d  (n: a @k,j,i sign; tile-corner max | elsewhere max)'%(lab,len(F)))
for r in R:
    if r[0]<=24 or r[0]%10==0 or r[0]>=len(F)-3: print('  %3d: %.2e @(%d,%d,%d) %+d; %.1e | %.1e'%(r[0],r[1],r[2],r[3],r[4],r[7],r[5],r[6]))
L=np.log(A); n0=np.arange(len(A))
for lo,hi in ((6,16),(8,30),(8,len(A)),(len(A)//2,len(A))):
    if hi<=len(A) and hi-lo>3: print('  gamma, cycles %d-%d: %.4f per cycle'%(lo+3,hi+2,np.exp(np.polyfit(n0[lo:hi],L[lo:hi],1)[0])))
