import re,bisect
S='/resnick/scratch/jingze/'; R=dict(H=S+'cand4_1209/runs/H_m/',P=S+'cand4_1209/runs/P_m/',c2=S+'cand2_1209/runs/m35_hydro/')
rd=lambda f:[z for z in (list(map(float,l.split())) for l in open(f) if l[0]!='#')]
D={a:(rd(p+'m35mms.hydro.hst'),rd(p+'m35mms.user.hst')) for a,p in R.items()}
def at(a,k,c,t):
    X=D[a][k]; T=[z[0] for z in X]; i=min(max(bisect.bisect(T,t),1),len(T)-1); u,v=X[i-1],X[i]; return u[c]+(v[c]-u[c])*(t-u[0])/(v[0]-u[0]) if v[0]>u[0] else v[c]
t0=777603; print('t-t0 | L_top H P P/H-1 | 1-KE H P | Etot H P | dt H P')
for s in (3,500,1000,2000,4000,6000,8000,10000,12500,15000,17500,19990): t=t0+s+3; print(s,f"{at('H',1,5,t):.5e} {at('P',1,5,t):.5e} {at('P',1,5,t)/at('H',1,5,t)-1:+.2e} | {at('H',0,7,t):.4e} {at('P',0,7,t):.4e} | {at('H',0,6,t):.8e} {at('P',0,6,t):.8e} | {at('H',0,1,t):.2f} {at('P',0,1,t):.2f}")
m=max(((abs(z[5]/at('H',1,5,z[0])-1),z[0]-t0) for z in D['P'][1] if z[0]-t0>2000)); print('max |L_top P/H-1| after 2e3 s',m); m=max(((abs(z[5]/at('H',1,5,z[0])-1),z[0]-t0) for z in D['P'][1])); print('max overall',m)
for a,p in R.items():
    t=open(p+'log',errors='replace').read(); c=re.findall(r'^CLEAN cycle (\d+) t2s (\d+) it (\d+) \(sum (\d+)\).* solves (\d+)',t,re.M); n=len(c); cy=len(set(q[0] for q in c)); its=sum(int(q[3]) for q in c); so=sum(int(q[4]) for q in c)
    e=[float(x) for x in re.findall(r'^elapsed=(\S+) cycle',t,re.M)]; w=sorted(e[i+1]-e[i] for i in range(50,len(e)-2))
    fl=re.findall(r'^CLEAN FALLBACK cycle (\d+): pos_gas (\d+) \(from E (\S+)\) e_floor (\d+) \(from gas (\S+),',t,re.M)
    print(a,'cycles',cy,'stages',n,f'solves/stage {so/n:.4f} iterations/stage {its/n:.3f} it/solve {its/so:.3f}','CW',t.count('CLEAN WARNING'),'NS',t.count('NOT settled'),'DT_RETRY',len(re.findall(r'^DT_RETRY',t,re.M)),'bad',len(re.findall(r'stage solve failed|not converged|FATAL',t)),'s/cycle med',round(w[len(w)//2],3),'pos_gas',sum(int(q[1]) for q in fl),'e_floor',sum(int(q[3]) for q in fl),'E',sum(float(q[4]) for q in fl))
    print('   passes lines:',re.findall(r'^.*pass(?:es)?.*$',t,re.M)[-2:] and [q[:200] for q in re.findall(r'^.*pass(?:es)?.*$',t,re.M)[-3:]])
