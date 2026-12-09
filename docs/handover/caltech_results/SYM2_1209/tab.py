# 09ce/09ch: dt, KE and surface-flow comparison from log + hst. tr = 252f0485b, sy = 6ee17c63a
import re,glob,sys,os
W='/resnick/scratch/jingze/sym2_1209'
def hst(f):
    L=open(f).read().splitlines(); h=[l for l in L if '[1]=' in l][0]
    n=[x.split('=')[1] for x in re.findall(r'\[\d+\]=\S+',h)]
    return n,[list(map(float,l.split())) for l in L if l and l[0]!='#']
for s in ('bsg','m35mms','t9l62','m35zams'):
    A={}
    for a in ('tr','sy'):
        d=f'{W}/{s}/{a}'
        if not os.path.isfile(d+'/log'): continue
        t=open(d+'/log',errors='replace').read()
        dt={int(c):float(x) for c,x in re.findall(r'^elapsed=\S+ cycle=(\d+) time=\S+ dt=(\S+)',t,re.M)}
        n,u=hst(glob.glob(d+'/*.user.hst')[0]); m,y=hst(glob.glob(d+'/*.hydro.hst')[0])
        A[a]=(dt,n,u,m,y,[t.count('CLEAN WARNING'),t.count('### FATAL'),len(re.findall(r'^DT_RETRY',t,re.M))])
    if len(A)<2: continue
    print(f'\n## {s}  rows',{a:len(v[2]) for a,v in A.items()})
    print('| cycle | dt tr | dt sy | KE tr | KE sy | KE sy/tr |\n|---|---|---|---|---|---|')
    ke=lambda a,c:sum(A[a][4][c][A[a][3].index(k)] for k in ('1-KE','2-KE','3-KE'))
    N=min(len(A[a][4]) for a in A)-1; N=min(N,max(A['tr'][0]),max(A['sy'][0]))
    for c in list(range(0,N+1,25)):
        k,q=ke('tr',c),ke('sy',c); print(f"| {c} | {A['tr'][0].get(c,0):.5g} | {A['sy'][0].get(c,0):.5g} | {k:.5e} | {q:.5e} | {q/k if k else float('nan'):.5f} |")
    for a in A:
        dt=A[a][0]; z=[(v,c) for c,v in dt.items() if c>20]; mx=max(dt.values()); print(a,'last cycle',max(dt),'min dt after 20:',min(z),'max',mx,'CW/FATAL/DT_RETRY',A[a][5])
    print('| quantity | tr | sy | rel. diff |\n|---|---|---|---|')
    def row(nm,f):
        p,q=f('tr'),f('sy'); print(f'| {nm} | {p:.8e} | {q:.8e} | {(q-p)/abs(p) if p else float("nan"):+.2e} |')
    for k in ('time','L_top','KE_int','M_tot','Mdot_top','Min_top','Lz_tot','Etot'): row('end '+k,lambda a:A[a][2][N][A[a][1].index(k)])
    row('end KE (hydro.hst)',lambda a:ke(a,N)); row('end mass (hydro.hst)',lambda a:A[a][4][N][A[a][3].index('mass')])
    for k in ('Mdot_top','Min_top'): row('mean last 100 '+k,lambda a:sum(r[A[a][1].index(k)] for r in A[a][2][N-99:N+1])/100)
