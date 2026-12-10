# t9l62's theta wall rows, switch off | on.  python3 wallrun.py TABLE T0 OFFDIR ONDIR [VETT_DIR]
# TABLE: the opacity table of wall4.py; T0: the restart's time (s); DIR/bin: hydro_w, vet, vet_vet, vet_face at equal cycles; lat_chi.py beside this file
import sys,glob,os,argparse,contextlib,io,numpy as np
def chi_of(path,tab,V):                                   # as in wall4.py
    import lat_chi as L
    with contextlib.redirect_stdout(io.StringIO()): h,deck,tb,rf,_,tu,du,ku,gm1=L.load(argparse.Namespace(dump=path,vett=V,grid=None,table=tab))
    d=h['dens'].astype(float); return d*ku*L.kappa(tb,gm1*h['eint']/d*tu,d*du),float(deck['rad_vet']['c_light'])
def main(tab,T0,off,on,V,chi_of=chi_of):
    sys.path[:0]=[V,os.path.dirname(os.path.abspath(__file__))]; import vett
    def index(d):
        o={}
        for k in('hydro_w','vet','vet_vet','vet_face'):
            for p in sorted(glob.glob(f'{d}/bin/*.{k}.0*.bin')):
                with open(p,'rb') as f: t=f.read(400).split(b'cycle=')[1].split()[0]
                o.setdefault(int(t),{})[k]=p
        return {c:q for c,q in o.items() if len(q)==4 or chi_of.__name__!='chi_of' and len(q)==3}
    A,B=index(off),index(on); C=sorted(set(A)&set(B)); print('common cycles',C); bad=[]
    for n,cy in enumerate(C):
        a,b=A[cy],B[cy]; R=lambda p:vett.read_bin(p); xa,xb=R(a['vet']),R(b['vet']); fa,fb=R(a['vet_face'])['vet_ex1'].astype(float),R(b['vet_face'])['vet_ex1'].astype(float)
        if xa['time']<=T0: print(f'=== cycle {cy}: start dumps equal',all(np.array_equal(xa[k],xb[k]) for k in xa if k.startswith('vet_')) and np.array_equal(fa,fb)); continue
        chi,c=chi_of(a.get('hydro_w'),tab,V); rf=np.asarray(xa['_x1f'],float); dr=np.diff(rf); t=xa['time']-T0; print(f"=== cycle {cy}, {t:.0f} s after the restart; on - off in time {xb['time']-xa['time']:+.1e} s")
        tau=np.cumsum((chi.mean((0,1))*dr)[::-1])[::-1]; cf=chi.copy(); cf[...,1:]=(chi[...,1:]*dr[1:]+chi[...,:-1]*dr[:-1])/(dr[1:]+dr[:-1]); n2=chi.shape[1]; mid=slice(n2//4,3*n2//4); D=[R(q['vet_vet'])['vet_d12'].astype(float) for q in(a,b)]
        Ea,Eb,Pa,Pb=[x[k].astype(float) for k in('vet_e','vet_phi1') for x in(xa,xb)]
        for lo,hi in((3,10),(1,3)):
            s=(tau>lo)&(tau<=hi); m=fa[:,mid][...,s].mean(); ph=lambda P,i,j:100*np.mean((P[:,i].mean(0)-P[:,j].mean(0))[s]/abs(P[:,mid].mean((0,1))[s]))
            print(f'tau {lo}-{hi}, {s.sum()} shells | middle mean of ex1 on/off - 1 {100*(fb[:,mid][...,s].mean()/m-1):+.2f} % | D12 jump low 1 - high 1 off {(D[0][:,0]-D[0][:,-1])[...,s].mean():+.2e} on {(D[1][:,0]-D[1][:,-1])[...,s].mean():+.2e}')
            for nm,i,j,l in(('low',0,1,2),('high',n2-1,n2-2,n2-3)):
                q=lambda f,u,v:(f[:,u]-f[:,v])[:,s]; ea,eb=q(fa,i,j),q(fb,i,j); g=1-np.exp(-c*cf[:,i][:,s]*t); ex=(g*ea).sum()/ea.sum(); gone=1-eb.mean()/ea.mean(); r23=100*(q(fb,j,l).mean()-q(fa,j,l).mean())/m; dE=100*(Eb[:,i][:,s].mean()/Ea[:,i][:,s].mean()-1)
                w=np.digitize((cf*dr)[:,i][:,s],[.003,.01,.03,.1]); bins=' '.join('%+.2f(%.2f; %.0f%%)'%(1-eb[w==k].mean()/ea[w==k].mean(),(g*ea)[w==k].sum()/ea[w==k].sum(),100*ea[w==k].sum()/ea.sum()) if (w==k).any() else '-' for k in range(5))
                print(f'  {nm:4s} row 1 - row 2 of phi_r over the middle: off {ph(Pa,i,j):+.1f} % on {ph(Pb,i,j):+.1f} % | ex1: GONE {gone:.3f}, possible by now {ex:.3f}, RATIO {gone/ex:.3f} | row 2 - row 3, on - off {r23:+.2f} % | E row 1 on/off - 1 {dE:+.3f} %'); print(f'       gone (possible; share of the excess) by chi dr < .003 | -.01 | -.03 | -.1 | more: {bins}')
                if n==len(C)-1: bad+=[(gone/ex,abs(r23),abs(dE))]
    q=np.array(bad); ok=((q[:,0]>=.8)&(q[:,0]<=1.2)).all() and (q[:,1]<5).all() and (q[:,2]<1).all(); print('LAST DUMP, RULE:','CAUSE' if ok else 'NOT THE CAUSE' if (q[:,0]<.5).all() else 'PARTLY OR UNCLEAR','| ratios',' '.join('%.3f'%v for v in q[:,0]),'(tau 3-10 low, high; tau 1-3 low, high)')
if __name__=='__main__': main(sys.argv[1],float(sys.argv[2]),sys.argv[3],sys.argv[4],sys.argv[5] if len(sys.argv)>5 else '/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean')
