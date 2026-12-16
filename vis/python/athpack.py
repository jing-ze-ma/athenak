"""
Packed AthenaK files (<output>/compress = true for bin and rst outputs): reader.

  open_binary(name)        file object of the plain file: the file itself, or a packed one
                           unpacked in memory (the bytes the run writes without compress,
                           but for the input keys in its parameter dump)
  python athpack.py IN OUT writes that plain file; IN alone prints the sizes

Format: src/outputs/io_wrapper.hpp (header, blocks, index, trailer) and
src/outputs/slab_codec.hpp (a block). Needs numpy only.
"""

import io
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


if __name__ == "__main__":
    with open(sys.argv[1], "rb") as f:
        index = read_index(f)
        if index is None:
            sys.exit("not a packed file")
        if len(sys.argv) > 2:
            with open(sys.argv[2], "wb") as g:
                g.write(unpack(f, index))
        nb, np_ = index[1][:, 1].sum(), index[1][:, 3].sum()
        print(f"{sys.argv[1]}: {nb} bytes packed into {np_} ({np_/max(nb, 1):.4f})")
