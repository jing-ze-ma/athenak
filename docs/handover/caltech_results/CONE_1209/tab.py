import re,statistics as S
W='/resnick/scratch/jingze/cone_1209/runs'; A={}
for a in('t0','c1','c2'):
    d=f'{W}/{a}_m'; t=open(d+'/log',errors='replace').read(); rd=lambda f:[list(map(float,l.split())) for l in open(f) if l[0]!='#']
    h,u=rd(d+'/m35mms.hydro.hst'),rd(d+'/m35mms.user.hst'); e={int(c):float(x) for x,c in re.findall(r'^elapsed=(\S+) cycle=(\d+)',t,re.M)}
    w={c:e[c+1]-e[c] for c in e if c+1 in e}; last=max(e); cy=[c for c in range(last-200,last-1) if c in w and c%100!=0 and (c+1)%100!=0]
    fl={int(c):int(n) for c,n in re.findall(r'<hydro> floor_audit cycle (\d+) \[update\].* floored (\d+)',t)}; fo={int(c):float(n) for c,n in re.findall(r'<hydro> floor_audit cycle (\d+) pay:.*retested (\S+) unflagged',t)}
    it=[(int(x),int(s),int(v)) for c,x,s,v in re.findall(r'^CLEAN cycle (\d+) t2s \d it (\d+) \(sum (\d+)\).*solves (\d+)',t,re.M) if int(c)>=last-200]
    A[a]=(h,u); k=sorted(fl); print(a,'rows',len(h),len(u),'s/cycle median last 200 (no dump cycles)',round(S.median(w[c] for c in cy),4),'n',len(cy),'| floored/cycle',(fl[k[-1]]-fl[k[0]])/(k[-1]-k[0]),'FOFC/cycle',round((fo[k[-1]]-fo[k[0]])/(k[-1]-k[0])),'| per stage it,sum,solves',[round(S.mean(q[i] for q in it),2) for i in range(3)],'CW',t.count('CLEAN WARNING'),'FATAL',t.count('### FATAL'),'DT_RETRY',len(re.findall(r'^DT_RETRY',t,re.M)))
n=min(len(v[0]) for v in A.values())
print('| +cycle | '+' | '.join(f'{q} {a}' for q in('time-8.64e5','dt','KE','L_top','Mdot_top','Min_top','Lz_tot') for a in A)+' |')
for i in [0,50,100,150,200,250,n-1]:
    r=[]
    for f in(lambda h,u:f'{h[0]-8.64e5:.1f}',lambda h,u:f'{h[1]:.3f}',lambda h,u:f'{sum(h[7:10]):.5e}',lambda h,u:f'{u[5]:.5e}',lambda h,u:f'{u[16]:.2e}',lambda h,u:f'{u[19]:.3e}',lambda h,u:f'{u[28]:.5e}'): r+=[f(A[a][0][i],A[a][1][i]) for a in A]
    print(f'| {i} | '+' | '.join(r)+' |')
def at(a,t,f):
    h,u=A[a]
    for j in range(1,len(h)):
        if h[j][0]>=t: x=(t-h[j-1][0])/(h[j][0]-h[j-1][0]); return f(h[j-1],u[j-1])*(1-x)+f(h[j],u[j])*x
print('equal star time, relative to t0:')
for t in (200,500,800,1000):
    print(t,{k:[f'{at(a,8.64e5+t,f)/at("t0",8.64e5+t,f)-1:+.2e}' for a in('c1','c2')] for k,f in dict(KE=lambda h,u:sum(h[7:10]),KE3=lambda h,u:h[9],Ltop=lambda h,u:u[5],Lz=lambda h,u:u[28],Min=lambda h,u:u[19],Etot=lambda h,u:u[18]).items()})
for a in('c1','c2'):
    for c in(173743,173752,173842,174042):
        for l in open(f'{W}/{a}_m/log',errors='replace'):
            if re.match(rf'(CLEAN FCONE|HRFLUX thin share) cycle {c} ',l): print(a,l.strip()[:190])
    print([l.strip() for l in open(f'{W}/{a}_m/log',errors='replace') if '<rad_vet> flux_cone' in l])
