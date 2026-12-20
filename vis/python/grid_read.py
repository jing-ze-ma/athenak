"""
Reader of the AthenaK grid output (<outputN> file_type = grid, src/outputs/grid.cpp):
every MeshBlock's logical location, level, face / centre positions in all three
directions (ghost cells included) and, on spherical-polar and cubed-sphere meshes, the
Cartesian (x, y, z) of the cell centres.  numpy only.

    import grid_read
    g = grid_read.read_grid("bin/star.grid.00000.grid")
    g["x1v"][m]          # centres of MeshBlock m (gid order), ghosts incl.
    g["x1v_active"][m]   # the same, active cells only (is..ie)
    g["x"][m], g["y"][m], g["z"][m]   # (k, j, i) arrays of the centres (cartesian = 1)
    g = grid_read.grid_for("bin/star.prim.00042.bin")   # the grid file of a snapshot

A binary snapshot (bin_convert.read_binary) stores its MeshBlocks in the same gid order,
so g["x1v_active"][m] belongs to the snapshot's MeshBlock m (with ghost_zones = true in
the snapshot block use g["x1v"][m]).
"""

import glob
import os
import re

import numpy as np


def read_grid(filename):
    """Read one grid file into a dict of numpy arrays (header values as int / float)."""
    with open(filename, "rb") as f:
        raw = f.read()
    end = raw.index(b"end of header\n") + len(b"end of header\n")
    lines = raw[:end].decode("ascii").splitlines()
    if not lines[0].startswith("Athena grid output version="):
        raise ValueError(filename + " is not an Athena grid output file")
    h = {"version": int(lines[0].split("=")[1])}
    for line in lines[1:-1]:
        k, v = line.strip().split("=", 1)
        if k in ("geometry",):
            h[k] = v
        elif k == "xyz range":
            h[k] = [int(x) for x in v.split()]
        elif re.fullmatch(r"[-+]?\d+", v):
            h[k] = int(v)
        else:
            h[k] = float(v)
    nmb = h["number of meshblocks"]
    rec = h["record size"]
    n1, n2, n3 = h["ncells1"], h["ncells2"], h["ncells3"]
    i0, i1, j0, j1, k0, k1 = h["xyz range"]
    ni, nj, nk = i1 - i0 + 1, j1 - j0 + 1, k1 - k0 + 1
    nxyz = ni * nj * nk if h["cartesian"] else 0
    fields = [("ints", "<i4", (8,)), ("ext", "<f8", (6,)),
              ("x1f", "<f8", (n1 + 1,)), ("x1v", "<f8", (n1,)),
              ("x2f", "<f8", (n2 + 1,)), ("x2v", "<f8", (n2,)),
              ("x3f", "<f8", (n3 + 1,)), ("x3v", "<f8", (n3,))]
    if nxyz:
        fields += [(c, "<f8", (nk, nj, ni)) for c in ("x", "y", "z")]
    dt = np.dtype(fields)
    if dt.itemsize != rec:
        raise ValueError("record size %d != layout %d" % (rec, dt.itemsize))
    r = np.frombuffer(raw, dtype=dt, count=nmb, offset=end)
    if len(r) != nmb:
        raise ValueError(filename + ": truncated")
    out = dict(h)
    ints = r["ints"]
    out["gid"], out["lx1"], out["lx2"], out["lx3"] = (ints[:, 0], ints[:, 1],
                                                      ints[:, 2], ints[:, 3])
    out["level"], out["panel"] = ints[:, 4], ints[:, 5]
    out["extents"] = r["ext"]   # x1min x1max x2min x2max x3min x3max (logical)
    for k in ("x1f", "x1v", "x2f", "x2v", "x3f", "x3v"):
        out[k] = np.array(r[k])
    act = {"1": (h["is"], h["ie"]), "2": (h["js"], h["je"]), "3": (h["ks"], h["ke"])}
    for d, (s, e) in act.items():
        out["x%sf_active" % d] = out["x%sf" % d][:, s:e + 2]
        out["x%sv_active" % d] = out["x%sv" % d][:, s:e + 1]
    if nxyz:
        for c in ("x", "y", "z"):
            out[c] = np.array(r[c])
    return out


def grid_for(snapshot, griddir=None):
    """The grid file in force for a snapshot (a .bin path, or a cycle number): the grid
    file (same basename) with the largest "first cycle" <= the snapshot's cycle (a later
    file number on a tie).  griddir defaults to the snapshot's directory (or bin/)."""
    if isinstance(snapshot, str):
        d = griddir or os.path.dirname(snapshot) or "."
        base = os.path.basename(snapshot).split(".")[0]
        with open(snapshot, "rb") as f:
            head = f.read(4096)
        c = int(re.search(rb"cycle=(-?\d+)", head).group(1))
        files = glob.glob(os.path.join(d, base + ".*.grid"))
    else:
        c = int(snapshot)
        files = glob.glob(os.path.join(griddir or "bin", "*.grid"))
    best, cb = None, None
    for fn in sorted(files):
        with open(fn, "rb") as f:
            head = f.read(4096)
        cg = int(re.search(rb"first cycle=(-?\d+)", head).group(1))
        if cg <= c and (cb is None or cg >= cb):
            best, cb = fn, cg
    if best is None:
        raise FileNotFoundError("no grid file for cycle %d" % c)
    return read_grid(best)
