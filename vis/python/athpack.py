"""
Packed AthenaK files (<output>/compress = true for bin and rst outputs): reader.

  open_binary(name)        file object of the plain file: the file itself, or a packed one
                           unpacked in memory (the bytes the run writes without compress,
                           but for the input keys in its parameter dump)
  python athpack.py IN OUT writes that plain file; IN alone prints the sizes
  python athpack.py --compare A B [processes]
                           are the MeshBlock records of two restart files, plain or
                           packed, the same bytes? (in pieces: for files of any size)

Format: src/outputs/io_wrapper.hpp (header, blocks, index, trailer) and
src/outputs/slab_codec.hpp (a block). Needs numpy only.
"""

import io
import multiprocessing
import struct
import sys

import numpy as np

MAGIC = b"AKPACK01"


def checksum(b):
    """slab_codec::Checksum"""
    w = np.frombuffer(b + b"\0" * (-len(b) % 8), "<u8")
    s = np.sum(w * (2 * np.arange(w.size, dtype=np.uint64) + np.uint64(1)))
    return (int(s) + len(b)) & 0xFFFFFFFFFFFFFFFF


def decode(b):
    """one block (bytes) to its array (n3, n2, n1); bytes for 1- and 5-byte elements"""
    esize, packed, mask, shift, n1, n2, n3, csum = struct.unpack("<4B3IQ", b[:24])
    b = b[24:]
    if checksum(b) != csum:
        raise ValueError("packed file: a block is damaged (checksum)")
    if esize == 1:
        return b
    if esize == 5 and not packed:
        return b
    ft, ut = ("<f4", np.uint32) if esize == 4 else ("<f8", np.uint64)
    if not packed:
        return np.frombuffer(b, ft).reshape(n3, n2, n1)
    n, bits = n1 * n2 * n3, 8 * np.dtype(ft).itemsize
    ng = (n + 31) // 32
    width = np.frombuffer(b, np.uint8, ng).astype(np.int64)
    start = ng + 4 * (np.cumsum(width) - width)
    data = np.frombuffer(b + b"\0" * 264, np.uint8)
    z = np.zeros((ng, 32), dtype=ut)
    for w in np.unique(width):
        if w == 0:
            continue
        g = np.nonzero(width == w)[0]
        nw = (4 * w + 7) // 8 + 1
        for g0 in range(0, g.size, 65536):
            gs = g[g0:g0 + 65536]
            q = data[start[gs][:, None] + np.arange(8 * nw)]
            q[:, 4 * w:] = 0
            q = q.view("<u8")
            one = np.empty((gs.size, 32), dtype=np.uint64)
            for i in range(32):
                a, s = divmod(i * int(w), 64)
                one[:, i] = q[:, a] >> np.uint64(s)
                if s:
                    one[:, i] |= q[:, a + 1] << np.uint64(64 - s)
            if w < 64:
                one &= np.uint64((1 << int(w)) - 1)
            z[gs] = one.astype(ut)
    z = z.ravel()[:n].reshape(n3, n2, n1)
    r = (z >> ut(1)) ^ (ut(0) - (z & ut(1)))
    for bit, axis in ((1, 2), (2, 1), (4, 0)):
        if mask & bit:
            np.cumsum(r, axis=axis, dtype=ut, out=r)
    neg = (r >> ut(bits - 1)).astype(bool)
    r[neg] ^= ut((1 << (8 * esize - 1 - shift)) - 1)
    r <<= ut(shift)   # (low bits that are 0 in the whole block)
    if esize == 5:   # (5-byte words, radvet::Rst40)
        return r.reshape(-1, 1).view(np.uint8)[:, :5].tobytes()
    return r.view(ft)


def read_index(fp):
    """(size of the header, index: plain offset, bytes, file offset, bytes) or None"""
    fp.seek(0, 2)
    size = fp.tell()
    if size > 32:
        fp.seek(size - 32)
        at, count, csum, magic = struct.unpack("<3Q8s", fp.read(32))
        if magic == MAGIC:
            fp.seek(at)
            raw = fp.read(32 * count)
            if checksum(raw) != csum:
                raise ValueError("packed file: the index is damaged")
            e = np.frombuffer(raw, "<u8").reshape(-1, 4).astype(np.int64)
            return int(e[:, 2].min()) if count else at, e
    return None


def unpack(fp, ix):
    """bytearray of the plain file"""
    head, ent = ix
    out = bytearray(int((ent[:, 0] + ent[:, 1]).max()) if len(ent) else head)
    fp.seek(0)
    h = fp.read(head)
    if h[:32] == b"Athena binary output version=1.3":
        v = b"1.2" if b"coordinate arrays=1" in h[:400] else b"1.1"
        h = h[:29] + v + h[32:]
    out[:head] = h
    i = h[:4000000].find(b"M1TIME2A")   # (restart: the packed flag of the version)
    if i >= 0 and h[:6] != b"Athena":
        ver, = struct.unpack("<i", h[i + 16:i + 20])
        out[i + 16:i + 20] = struct.pack("<i", ver & ~0x200)
    view = memoryview(out)
    for at, n, fat, fn in ent[np.argsort(ent[:, 2])]:
        fp.seek(int(fat))
        a = decode(fp.read(int(fn)))
        view[at:at + n] = a if isinstance(a, bytes) else a.tobytes()
    view.release()
    return out


def open_binary(name):
    """open(name, 'rb'), unpacked in memory if it is a packed file"""
    fp = open(name, "rb")
    ix = read_index(fp)
    if ix is None:
        fp.seek(0)
        return fp
    with fp:
        return io.BytesIO(unpack(fp, ix))


def read_array(fp, dtype, count):
    """np.fromfile, also from open_binary's memory file"""
    if not isinstance(fp, io.BytesIO):
        return np.fromfile(fp, dtype=dtype, count=count)
    return np.frombuffer(fp.read(int(count) * np.dtype(dtype).itemsize), dtype).copy()


class Records:
    """the MeshBlock records (what follows the header) of a restart file"""

    def __init__(self, name):
        self.fp = open(name, "rb")
        self.size = self.fp.seek(0, 2)
        ix = read_index(self.fp)
        self.ent = None
        if ix is not None:
            e = ix[1][np.argsort(ix[1][:, 0])]
            self.start, self.ent = ix[0], e
            self.length = int((e[:, 0] + e[:, 1]).max()) - ix[0]
            return
        self.fp.seek(0)
        b = self.fp.read(4000000)
        i = b.index(b"<par_end>") + 10
        nmb, = struct.unpack("<i", b[i:i + 4])
        for s in range(i, len(b) - 8):   # (the record size stands before the records)
            if struct.unpack("<Q", b[s:s + 8])[0] * nmb == self.size - s - 8:
                self.start, self.length = s + 8, self.size - s - 8
                return
        raise ValueError(name + ": not a restart file")

    def pieces(self):
        if self.ent is not None:
            return [(int(a) - self.start, int(n)) for a, n, _, _ in self.ent]
        st = 1 << 22
        return [(a, min(st, self.length - a)) for a in range(0, self.length, st)]

    def get(self, at, n):
        if self.ent is None:
            self.fp.seek(self.start + at)
            return self.fp.read(n)
        out, lo = bytearray(n), at + self.start
        e = self.ent
        for a, m, f, k in e[(e[:, 0] < lo + n) & (e[:, 0] + e[:, 1] > lo)]:
            self.fp.seek(int(f))
            b = decode(self.fp.read(int(k)))
            b = b if isinstance(b, bytes) else b.tobytes()
            i, j = max(int(a), lo), min(int(a + m), lo + n)
            out[i - lo:j - lo] = b[i - int(a):j - int(a)]
        return bytes(out)


def _same(job):
    names, pieces = job
    a, b = Records(names[0]), Records(names[1])
    return sum(a.get(*p) != b.get(*p) for p in pieces)


def compare(name_a, name_b, nproc=16):
    """(pieces compared, pieces that differ); -1 differ: the lengths do"""
    a, b = Records(name_a), Records(name_b)
    if a.length != b.length:
        return 0, -1
    # (bytes that a packed file does not hold were never written: not compared)
    p = a.pieces() if a.ent is not None else b.pieces()
    jobs = [((name_a, name_b), p[i:i + 16]) for i in range(0, len(p), 16)]
    with multiprocessing.Pool(nproc) as pool:
        return len(p), sum(pool.imap_unordered(_same, jobs))


if __name__ == "__main__" and sys.argv[1:2] == ["--compare"]:
    np0, nd = compare(*sys.argv[2:4], *[int(x) for x in sys.argv[4:5]])
    print(f"{np0} pieces, {nd} differ: " + ("SAME" if nd == 0 and np0 else "DIFFERENT"))
    sys.exit(0 if nd == 0 and np0 else 1)
elif __name__ == "__main__":
    with open(sys.argv[1], "rb") as f:
        index = read_index(f)
        if index is None:
            sys.exit("not a packed file")
        if len(sys.argv) > 2:
            with open(sys.argv[2], "wb") as g:
                g.write(unpack(f, index))
        nb, np_ = index[1][:, 1].sum(), index[1][:, 3].sum()
        print(f"{sys.argv[1]}: {nb} bytes packed into {np_} ({np_/max(nb, 1):.4f})")
