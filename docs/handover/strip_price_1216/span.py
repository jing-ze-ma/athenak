import os,re,sys
W=(sys.argv[1] if len(sys.argv)>1 else '.')+'/sp_'
def T(a):
    f=W+a+'/kernels.txt'; return {x[2].strip():(float(x[0]),int(x[1])) for x in (l.split(None,2) for l in open(f))} if os.path.exists(f) else None
pat=r'vet_(stsh|strip|foot|vgd)|cln_gd'
for a in ('base','strip','one'):
    A,B=T(('strip' if a=='one' else a)+'_1'),T(a+'_9') or T(a+'_9c')
    s=open(W+a+'_1/log',errors='replace').read() if os.path.exists(W+a+'_1/log') else ''
    for nm,K in (('start + 1 step',A),('8 steps (difference)',{k:(B[k][0]-A.get(k,(0,0))[0],B[k][1]-A.get(k,(0,0))[1]) for k in B} if A and B else None)):
        if not K: print(a,nm,'missing'); continue
        r=sorted([(t,c,n) for n,(t,c) in K.items() if re.match(pat,n) and 'table' not in n],reverse=True); R=sum(x[0] for x in r); sw=K.get('cln_gd',(0,0))[1]
        ns=[c for t,c,n in r if n==('vet_foot_shell' if a=='base' else 'vet_stsh_sum')]; sh=(ns[0]/2./max(sw,1)) if ns else 0
        print('%s %s: builds %d, shell passes per direction half %.0f, rays %.3f s, %.1f ms per build, %.3f ns per ray | all kernels %.2f s'%(a,nm,sw,sh,R,1e3*R/max(sw,1),1e9*R/max(sw*126*16384*sh,1),sum(t for t,c in K.values())))
        print('     ','; '.join('%s %.1f ms x%.0f'%(n,1e3*t/max(sw,1),c/max(sw,1)) for t,c,n in r[:14]))
