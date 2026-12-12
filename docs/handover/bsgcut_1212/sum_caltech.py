import re,sys,numpy as np,collections
for f in sys.argv[1:]:
    L=[l for l in open(f,errors='replace') if l.startswith('DBG BSGCUT')]
    g=lambda k:np.array([float(re.search(r' '+re.escape(k)+r' (\S+)',l)[1]) for l in L])
    cy=g('cyc');E=g('E');fce=g('F/cE');X=g('X');fcx=g('F/cX');mg=g('margin');rdN=g('rdN');rdL=g('rdL');tk=g('take');flo=g('flo');ewb=g('e_wb');dp=g('dE_post');r=g('r');red=g('redo');ret=g('retry');near=g('near')
    pt=[l.split('| PT ')[1].split()[1:] for l in L]
    print('==',f,len(L),'lines; per cycle',dict(collections.Counter(cy.astype(int))),'| redo',dict(collections.Counter(red.astype(int))),'retry',dict(collections.Counter(ret.astype(int))))
    print(' r %.4e..%.4e (%d distinct) | E %.3e..%.3e | F/cE-1: med %.2e max %.2e'%(r.min(),r.max(),len(set(r)),E.min(),E.max(),np.median(fce-1),(fce-1).max()))
    print(' wb: F/cX med %.6f min %.6f max %.6f | near %d/%d | margin<=0: %d, |margin|/X<1e-12: %d'%(np.median(fcx),fcx.min(),fcx.max(),int(near.sum()),len(L),(mg<=0).sum(),(abs(mg)/X<1e-12).sum()))
    print(' rdN<0 %d, rdN<-margin (past margin) %d, rdL vs rdN max rel diff %.2e | take>0 %d, flo=1 %d | e_wb==E %d, dE_post!=0 %d (max |dE_post|/E %.1e) | X==e_wb %d, (X-e_wb)/X med %.2e'%((rdN<0).sum(),(rdN<-np.maximum(mg,0)).sum(),np.max(abs(rdL-rdN)/np.maximum(abs(rdN),1e-300)),(tk>0).sum(),(flo==1).sum(),(ewb==E).sum(),(dp!=0).sum(),np.max(abs(dp)/E),(X==ewb).sum(),np.median((X-ewb)/X)))
    print(' PT cols 2-6 distinct sets:',len(set(tuple(p) for p in pt)))
