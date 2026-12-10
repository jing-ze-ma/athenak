import struct,numpy as np,re
class Rst:
    def __init__(s,p):
        s.f=f=np.memmap(p,np.uint8,'r'); head=s.head=bytes(f[:4000000]); e=head.index(b'<par_end>')+9; e=head.index(b'\n',e-1)+1; s.deck=head[:e]; s.nmb,lev=struct.unpack_from('2i',head,e); o=e+8+72; s.size=struct.unpack_from('<9d',head,e+8); mi=s.mi=struct.unpack_from('19i',head,o); bi=struct.unpack_from('19i',head,o+76); s.time,s.dt,s.cyc=struct.unpack_from('<2di',head,o+152); s.loc=np.frombuffer(head,np.int32,5*s.nmb,o+172).reshape(s.nmb,5)
        s.ng,s.n1,s.n2,s.n3=bi[:4]; g=2*s.ng; s.N=(s.n3+g,s.n2+g,s.n1+g); s.nc=int(np.prod(s.N)); t=head.index(b'M1TIME2A',o+172); nb=struct.unpack_from('<Q',head,t+8)[0]; s.t2=struct.unpack_from('2i',head,t+16)+struct.unpack_from('6i',head,t+24); s.bx=np.frombuffer(head,np.dtype([('f','<u8'),('lo','<i4',3),('hi','<i4',3)]),(nb-32)//32,t+48)
        s.sz=np.where(s.bx['hi'][:,0]<s.bx['lo'][:,0],0,np.prod(s.bx['hi']-s.bx['lo']+1,axis=1,dtype=np.int64)); s.off=np.r_[0,np.cumsum(s.sz)]
        for h in range(t+16+nb,len(head)-8):
            d=struct.unpack_from('<Q',head,h)[0]
            if d>0 and h+8+d*s.nmb==len(f): break
        else: raise SystemExit('data start not found')
        s.h,s.d=h,d; s.tail=head[t+16+nb:h]; n3,n2,n1=s.N; s.face=((n3,n2,n1+1),(n3,n2+1,n1),(n3+1,n2,n1)); s.nface=sum(int(np.prod(q)) for q in s.face); s.M={(int(l[1]),int(l[2])):m for m,l in enumerate(s.loc)}
    def rec(s,m): return s.h+8+m*s.d
    def raw(s,q,shape): n=int(np.prod(shape)); return np.frombuffer(s.f[q:q+8*n],'<f8').reshape(shape)
