import re
G='/resnick/groups/carnegie_poc/jingze/prodc_1207/m35mms'; P='/resnick/scratch/jingze/prodc_1207/m35mms'
def it(d):
    for (a,b) in [(d+'/m35mms.user.hst',d+'/m35mms.hydro.hst')]:
        fa,fb=open(a),open(b); n=None
        for x,y in zip(fa,fb):
            if '[1]=' in x: n=[z.split('=')[1] for z in re.findall(r'\[\d+\]=\S+',x)]; m=[z.split('=')[1] for z in re.findall(r'\[\d+\]=\S+',y)]; continue
            if x[0]=='#' or y[0]=='#': continue
            yield n,list(map(float,x.split())),m,list(map(float,y.split()))
last=-1e9; print('t  Lz_tot  Lz_hflx  Lz_rflx  KE1  KE2  KE3  L_top dt')
for d,tmax in((G,5.188e5),(P,1e30)):
    for n,u,m,y in it(d):
        t=u[0]
        if t>tmax: break
        if t-last>=3e4 or (t>=8.64e5 and t!=last):
            g=lambda k:u[n.index(k)]; print(f"{t:.4e} {g('Lz_tot'):.4e} {g('Lz_hflx'):.3e} {g('Lz_rflx'):.3e} {y[m.index('1-KE')]:.3e} {y[m.index('2-KE')]:.3e} {y[m.index('3-KE')]:.3e} {g('L_top'):.4e} {u[1]:.2f}"); last=t
