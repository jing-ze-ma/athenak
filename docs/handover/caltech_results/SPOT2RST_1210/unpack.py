# from unpack import load; A = load('now1_300_1.npz','now1_300_2.npz',...): dict of double arrays [k, j, i], bit for bit the restart's
import lzma,numpy as np
def load(*files):
    A={}
    for p in files:
        z=np.load(p)
        for n in z.files:
            if n.startswith('xz_'):
                s=tuple(z['shape_'+n[3:]]); u=np.frombuffer(lzma.decompress(z[n].tobytes()),np.uint8).reshape(8,-1).T.copy().view('<u8').reshape(s); A[n[3:]]=np.bitwise_xor.accumulate(u,axis=-1).view('<f8')
            elif not n.startswith('shape_'): A[n]=z[n]
    return A
