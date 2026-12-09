import re,glob,statistics as S
P='/resnick/scratch/jingze/prodc_1207/m35mms'; W='/resnick/scratch/jingze/dev_1209'; C0=173743
def hst(f,tail=None):
    L=open(f).read().splitlines(); h=[l for l in L if '[1]=' in l][0]; n=[x.split('=')[1] for x in re.findall(r'\[\d+\]=\S+',h)]
    D=[list(map(float,l.split())) for l in L if l and l[0]!='#']; return n,(D[-tail:] if tail else D)
def load(d,log,tail=None):
    u=hst(glob.glob(d+'/*.user.hst')[0],tail); y=hst(glob.glob(d+'/*.hydro.hst')[0],tail); fl={};ffc={}
    for l in open(d+'/'+log,errors='replace'):
        m=re.match(r'<hydro> floor_audit cycle (\d+) \[update\].* floored (\d+)',l)
        if m: fl[int(m[1])]=int(m[2])
        m=re.match(r'<hydro> floor_audit cycle (\d+) pay:.*retested (\S+) unflagged',l)
        if m: ffc[int(m[1])]=float(m[2])
    return u,y,fl,ffc
A={'prod':load(P,'log3',1003),'tr':load(W+'/tr','log'),'sy':load(W+'/sy','log')}
for a,(u,y,fl,ff) in A.items(): print(a,'rows',len(u[1]),len(y[1]),'t',u[1][0][0],u[1][-1][0],'floor cycles',min(fl),max(fl))
def q(a,i,k):
    u,y,_,_=A[a]
    if k=='KE': return sum(y[1][i][y[0].index(x)] for x in('1-KE','2-KE','3-KE'))
    return u[1][i][u[0].index(k)]
K=['dt','KE','L_top','Mdot_top','Min_top','Lz_tot']
print('| +cycle | '+' | '.join(f'{k} {a}' for k in K for a in('tr','sy'))+' |')
n=min(len(A['tr'][0][1]),len(A['sy'][0][1]),len(A['tr'][1][1]),len(A['sy'][1][1]))-1
for i in range(0,n+1,50): print(f'| {i} | '+' | '.join(f'{q(a,i,k):.5g}' if k!='KE' else f'{q(a,i,k):.5e}' for k in K for a in('tr','sy'))+' |')
print('stats: mean / min / max / std')
for k in K:
    for a in A:
        m=min(len(A[a][0][1]),len(A[a][1][1])); v=[q(a,i,k) for i in range(max(0,m-1000),m)]; 
        if a=='prod' and k=='dt': v=v[:-2]
        print(k,a,f'{S.mean(v):.6e} {min(v):.6e} {max(v):.6e} {S.pstdev(v):.2e}')
for a,(u,y,fl,ff) in A.items():
    c1=max(fl); c0=max(min(fl),c1-990); c=[x for x in sorted(fl) if x>=c0]
    d=lambda D,x,z:(D[z]-D[x])/(z-x); bl=[round(d(fl,s,s+100)) for s in range(c0,c1-100,100) if s in fl and s+100 in fl]
    fb=[round(d(ff,s,s+100)) for s in range(c0,c1-100,100) if s in ff and s+100 in ff]
    print(a,'floored cells/cycle',round(d(fl,c0,c1),1),'per 100-cycle block',bl,'| FOFC retested/cycle',round(d(ff,c0,c1)),fb)
for a in('tr','sy'):
    t=open(f'{W}/{a}/log',errors='replace').read(); print(a,'CW',t.count('CLEAN WARNING'),'FATAL',t.count('### FATAL'),'DT_RETRY',len(re.findall(r'^DT_RETRY',t,re.M)),'from-file notices',len(re.findall('from the restart file',t)))
    e=[(int(c),float(x)) for x,c in re.findall(r'^elapsed=(\S+) cycle=(\d+)',t,re.M)]; print('s/cycle median',S.median(e[i+1][1]-e[i][1] for i in range(50,len(e)-2)))
r=[q('sy',i,'dt')/q('tr',i,'dt') for i in range(n+1)]; print('dt sy/tr min max',min(r),max(r),'mean',S.mean(r))
