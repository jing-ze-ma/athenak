import re,glob,statistics as S
W='/resnick/scratch/jingze/cand_1209/runs/'; rd=lambda f:[list(map(float,l.split())) for l in open(f) if l[0]!='#']; D={}
for a in('bsg_1mean','bsg_2hydro','bsg_3mean'):
    d=W+a; t=open(d+'/log',errors='replace').read(); e={int(c):float(x) for x,c in re.findall(r'^elapsed=(\S+) cycle=(\d+)',t,re.M)}; w=[e[c+1]-e[c] for c in range(2,29)]; pk=0
    for f in glob.glob(d+'/*-Cuda.memspace_usage'):
        for l in open(f):
            p=l.split()
            if l[0]!='#' and len(p)>=3: pk=max(pk,float(p[2]))
    h,u=rd(glob.glob(d+'/*.hydro.hst')[0]),rd(glob.glob(d+'/*.user.hst')[0]); D[a]=(h,u); bk=re.findall(r'^HRFLUX books cycle (\d+) res_E (\S+) res_p (\S+) (\S+) (\S+)',t,re.M); z=[b for b in bk if int(b[0])>=1]
    it=re.findall(r'^CLEAN cycle (\d+) t2s \d it (\d+) \(sum (\d+)\).*solves (\d+)',t,re.M); it=[x for x in it if int(x[0])>=10]
    print(a,'median s/cycle 2-28',round(S.median(w),4),'cycle0',round(e[1]-e[0],2),'peak MiB',round(pk),'max|res_E|',max(abs(float(b[1])) for b in z),'max|res_p| r',max((abs(float(b[2])),int(b[0])) for b in z),'th,ph',max(abs(float(b[3])) for b in z),max(abs(float(b[4])) for b in z),'last',z[-1][1:],'sum/solves per stage',round(S.mean(int(x[2]) for x in it),1),round(S.mean(int(x[3]) for x in it),2),'CW',t.count('CLEAN WARNING'),'FATAL',t.count('### FATAL'),'closure',re.findall(r'^HRFLUX first-step closure.*',t,re.M)[-1:])
a,b=D['bsg_1mean'],D['bsg_2hydro']; print('bitwise mean repeat:',D['bsg_1mean']==D['bsg_3mean'])
for i in (0,1,2,3,5,8,12,16,20,24,29): print(i,f'dt {a[0][i][1]:.3f}/{b[0][i][1]:.3f} t {a[0][i][0]:.0f}/{b[0][i][0]:.0f} KE1 {a[0][i][7]:.4e}/{b[0][i][7]:.4e} KE2 {a[0][i][8]:.3e}/{b[0][i][8]:.3e} KE3 {a[0][i][9]:.3e}/{b[0][i][9]:.3e} L_top {a[1][i][5]:.5e}/{b[1][i][5]:.5e} L_int {a[1][i][4]:.5e}/{b[1][i][4]:.5e}')
