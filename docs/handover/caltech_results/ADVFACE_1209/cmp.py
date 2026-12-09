import re
W='/resnick/scratch/jingze/adv_1209/runs/'; P='/resnick/scratch/jingze/prodc_1207/m35mms/m35mms'
rd=lambda f,t0=0:[z for z in (list(map(float,l.split())) for l in open(f) if l[0]!='#') if z[0]>=t0]
R={}
for a in('A0','A1'): R[a]=(rd(f'{W}{a}_m/m35mms.hydro.hst'),rd(f'{W}{a}_m/m35mms.user.hst'))
R['prod']=(rd(P+'.hydro.hst',777600),rd(P+'.user.hst',777600))
def at(a,t):
    h,u=R[a]; n=min(len(h),len(u)); j=min(range(n),key=lambda i:abs(h[i][0]-t)); return h[j],u[j]
t0=777603; te=min(R[a][0][-1][0] for a in('A0','A1')); n=[0,50,300] ; print('by cycle:')
for i in (0,1,20,100,200,288,300):
    if all(len(R[a][1])>i and len(R[a][0])>i for a in('A0','A1')): print(i,' | '.join(f"{a} t+{R[a][0][i][0]-t0:.0f} dt {R[a][0][i][1]:.3f} KE {sum(R[a][0][i][7:10]):.5e} L_top {R[a][1][i][5]:.5e} Lz {R[a][1][i][28]:.5e}" for a in('A0','A1')))
print('by star time: t-t0 | 1-KE A0 A1 prod (1e39) | ratio A1/A0 | 2-KE | 3-KE | L_top/1e37 | L_int | dt')
s=0
while t0+s<=te+1:
    z={a:at(a,t0+s) for a in R}; f=lambda g,sc=1:' '.join(f'{g(*z[a])/sc:.4f}' for a in('A0','A1','prod')); print(f"{s:.0f} | {f(lambda h,u:h[7],1e39)} | {z['A1'][0][7]/z['A0'][0][7]:.4f} | {f(lambda h,u:h[8],1e38)} | {f(lambda h,u:h[9],1e38)} | {f(lambda h,u:u[5],1e37)} | {f(lambda h,u:u[4],1e37)} | {f(lambda h,u:h[1])}"); s+=max(250,(te-t0)//12//250*250)
for a in('A0','A1'):
    t=open(f'{W}{a}_m/log',errors='replace').read(); e=[float(x) for x in re.findall(r'^elapsed=(\S+) cycle',t,re.M)]; w=sorted(e[i+1]-e[i] for i in range(20,len(e)-1)); fc=re.findall(r'^CLEAN FCONE cycle \d+ t2s \d cells (\d+)',t,re.M); print(a,'cycles',len(e),'median s/cycle',round(w[len(w)//2],4),'CW',t.count('CLEAN WARNING'),'bad',len(re.findall(r'stage solve failed|DT_RETRY cycle=|backward-Euler solve not converged|FATAL',t)),'limiter cells last',fc[-1:] ,'books',re.findall(r'^HRFLUX books.*',t,re.M)[-1:])
