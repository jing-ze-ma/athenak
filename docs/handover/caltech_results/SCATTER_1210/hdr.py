# find (time, dt, ncycle=32253) right after <par_end> in the t9 restart header; print their offsets and values
import struct,sys
p=sys.argv[1]; b=open(p,'rb').read(400000); e=b.index(b'<par_end>')+len(b'<par_end>')
for o in range(e,e+4000):
    t,dt=struct.unpack_from('<dd',b,o); n=struct.unpack_from('<i',b,o+16)[0]
    if n==32253 and 2.9e6<t<3.1e6 and 90<dt<100: print('time at',o,repr(t),'dt at',o+8,repr(dt),'ncycle at',o+16,n)
