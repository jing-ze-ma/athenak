# 09i308: per shell the largest and 99.9 percentile of chi dr of a cell, chi = kappa_R(rho, T_gas) rho. STAR HYDRO.bin CUT
import sys,os,re,numpy as np
s,fn,cut=sys.argv[1],sys.argv[2],int(sys.argv[3]); F='/resnick/groups/carnegie_poc/jingze/fresh_prod_1120/'
c=dict(t9l62=(F+'tables/rosseland_mesakap_gs98_x0.70_z0.02.txt','0.674','3.6e-19'),bsgs=(F+'bsg/rosseland_mesakap_gs98_x0.70_z0.008.txt','0.62','6.15245e-14'))[s]
R=os.path.dirname(os.path.dirname(fn)); base='bsgs3d' if s=='bsgs' else 't9l62'; D='/resnick/scratch/jingze/clear_1216/in_'+s; os.makedirs(D,exist_ok=True)
import glob
for a,b in ((sorted(glob.glob(R+'/log*'))[0],'log'),(R+'/%s.x1grid.txt'%base,base+'.x1grid.txt')):
    if not os.path.lexists(D+'/'+b): os.symlink(a,D+'/'+b)
os.environ.update(ANA_OPAC=c[0],ANA_BASE=base,ANA_MU=c[1],ANA_DFLOOR=c[2],ANA_RSLAB='1e99',ANA_RFLX='1e98',ANA_RANCH='1'); sys.path.insert(0,'/resnick/scratch/jingze/consist_1215'); sys.argv=['a',D]; import ana
K=ana.Kappa(); x=ana.faces(); dr=np.diff(x); r=.5*(x[1:]+x[:-1]); b=ana.bc.read_binary(fn); w,fac=ana.assemble(b); n=len(r); M=np.zeros(n);P=np.zeros(n);md=np.zeros(n);fl=np.zeros(n); dfl=float(c[2])
for i in range(n):
    rho=w['dens'][...,i]; T=(ana.GAM-1)*w['eint'][...,i]*ana.MUK/rho; t=K(rho,T)*rho*dr[i]; M[i]=t.max(); P[i]=np.percentile(t,99.9); md[i]=np.median(t); fl[i]=(rho<=1.01*dfl).mean()
print('#####',s,os.path.basename(fn),'cycle',b['cycle'],'time',b['time'],'shells',n,'| first shell above the ray cut',cut,'| shells above the cut',n-cut)
for nm,q in(('largest cell',M),('99.9 percentile',P),('median',md)): print('  %-16s below 1e-3: %4d  1e-2: %4d  0.1: %4d  1: %4d   of %d'%(nm,*[(q[cut:]<u).sum() for u in(1e-3,1e-2,.1,1)],n-cut))
for nm,q in(('largest cell',M),('99.9 percentile',P)):
    o=[]
    for u in(1e-3,1e-2,.1,1):
        j=np.nonzero(q[cut:]>=u)[0]; k=cut+j.max()+1 if len(j) else cut; o.append('%g: all shells from %s'%(u,'%d (r %.3e)'%(k,r[k]) if k<n else 'none')); 
    print('  %-16s clear from here outward: '%nm+' | '.join(o))
with open('/resnick/scratch/jingze/clear_1216/shells_%s.txt'%s,'w') as f:
    f.write('# %s %s cycle %s: shell (0 = innermost), r [cm], dr, largest, 99.9 percentile and median of kappa_R rho dr of a cell, share of cells at the density floor\n'%(s,os.path.basename(fn),b['cycle']))
    for i in range(n): f.write('%d %.5e %.4e %.4e %.4e %.4e %.4f%s\n'%(i,r[i],dr[i],M[i],P[i],md[i],fl[i],'' if i>=cut else ' below_cut'))
