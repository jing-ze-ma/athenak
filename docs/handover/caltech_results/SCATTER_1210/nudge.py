import struct,sys,numpy as np
p=sys.argv[1]; o=50463; f=open(p,'r+b'); f.seek(o); dt=struct.unpack('<d',f.read(8))[0]; x=dt
for _ in range(4): x=float(np.nextafter(x,np.inf))
f.seek(o); f.write(struct.pack('<d',x)); f.close(); print('dt %r -> %r (4 ulp up, rel %.2e)'%(dt,x,x/dt-1))
