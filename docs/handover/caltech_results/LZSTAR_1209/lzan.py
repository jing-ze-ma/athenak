import re,bisect,statistics as st
R={a:f'/resnick/scratch/jingze/cand4_1209/runs/lz_{a}/' for a in('ring','star')}; rd=lambda f:[list(map(float,l.split())) for l in open(f) if l[0]!='#']
def uniq(X):
    Y=[]
    for z in X:
        if not Y or z[0]>Y[-1][0]: Y.append(z)
    return Y
D={a:(uniq(rd(p+'m35mms.hydro.hst')),uniq(rd(p+'m35mms.user.hst'))) for a,p in R.items()}
def at(a,k,c,t): X=D[a][k]; T=[z[0] for z in X]; i=min(max(bisect.bisect(T,t),1),len(T)-1); u,v=X[i-1],X[i]; return u[c]+(v[c]-u[c])*(t-u[0])/(v[0]-u[0])
t0=797603; e=D['ring'][1][-1][0]
print('L_top max after 2e3',max((abs(z[5]/at('ring',1,5,z[0])-1),z[0]-t0) for z in D['star'][1] if z[0]-t0>2000 and z[0]<=e))
for s in(5000,10000,15000,19900): t=t0+s; print(s,'1-,2-,3-KE ring',*['%.4e'%at('ring',0,c,t) for c in(7,8,9)],'star',*['%.4e'%at('star',0,c,t) for c in(7,8,9)],'L_z tot',*['%.4e'%at(a,1,28,t) for a in R])
for a,p in R.items():
    t=open(p+'log',errors='replace').read(); c=re.findall(r'^CLEAN cycle (\d+) t2s (\d+) it (\d+) \(sum (\d+)\).* solves (\d+)',t,re.M); n=len(c); so=sum(int(q[4]) for q in c); its=sum(int(q[3]) for q in c); b=[abs(float(q)) for q in re.findall(r'^HRFLUX books cycle \d+ res_E \S+ res_p \S+ \S+ (\S+)',t,re.M)]; dt=[float(q) for q in re.findall(r'^elapsed=\S+ cycle=\d+ time=\S+ dt=(\S+)',t,re.M)][:-1]
    el=[float(x) for x in re.findall(r'^elapsed=(\S+) cycle',t,re.M)]; w=sorted(el[i+1]-el[i] for i in range(50,len(el)-2)); cy=len(dt); cone=re.findall(r'flux_cone: cell-solves cut=(\d+) momentum cut[^=]*=(\S+) (\S+) (\S+)',t); smi=max(float(l.split(',')[1]) for l in open(p+'smi.txt') if ',' in l)
    print(a,'cycles',cy,f'solves/stage {so/n:.4f} it/stage {its/n:.3f}','L_z book n',len(b),'median %.3e max %.3e'%(st.median(b),max(b)),'CW',t.count('CLEAN WARNING'),'DT_RETRY',len(re.findall(r'^DT_RETRY',t,re.M)),'failed',len(re.findall(r'stage solve failed|not converged|FATAL',t)),'dt median %.4f min %.4f'%(st.median(dt),min(dt)),'s/cycle %.3f'%w[len(w)//2],'cone',cone,'per cycle',int(cone[-1][0])/cy if cone else None,'smi MiB',smi); print('   ',[q[:330] for q in re.findall(r'^### NOTE cycle.*lz_return.*',t,re.M)[-1:]])
