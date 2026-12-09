import re,math
P='/resnick/scratch/jingze/prodc_1207/m35mms/m35mms'
H=[l for l in open(P+'.hydro.hst') if l[0]!='#']; U=[l for l in open(P+'.user.hst')]; n=[z.split('=')[1] for z in re.findall(r'\[\d+\]=\S+',[l for l in U if '[1]=' in l][0])]; U=[l for l in U if l[0]!='#']
h=[list(map(float,l.split())) for l in H]; u=[list(map(float,l.split())) for l in U]
print('t mass 1-mom KE1 | KE_int KEr_int M_int Mr_int Etot M_tot')
last=0
for a,b in zip(h,u):
    if a[0]-last>=2e4: print(f'{a[0]:.3e} {a[2]:.6e} {a[3]:.3e} {a[7]:.3e} |',*(f'{b[n.index(k)]:.5e}' for k in('KE_int','KEr_int','M_int','Mr_int','Etot','M_tot'))); last=a[0]
x=[(a[0],math.log(a[7])) for a in h if 6.8e5<a[0]<8.64e5]; mx=sum(p[0] for p in x)/len(x); my=sum(p[1] for p in x)/len(x); s=sum((p[0]-mx)*(p[1]-my) for p in x)/sum((p[0]-mx)**2 for p in x); r=sum((p[1]-my-s*(p[0]-mx))**2 for p in x)/sum((p[1]-my)**2 for p in x)
print('KE1 fit 6.8e5..8.64e5: e-fold',1/s,'s doubling',math.log(2)/s,'1-R2',r)
k=[a[7] for a in h if a[0]>8e5]; print('monotonic fraction last 6.4e4 s:',sum(k[i+1]>k[i] for i in range(len(k)-1))/(len(k)-1))
