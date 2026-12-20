#!/usr/bin/env python3
"""grid output (<outputN> file_type = grid) CPU test on cart / stretched cart / sp / cs (1 and 2
ranks): grid file vs Coordinates (bitwise), bin / rst / hst unchanged (bitwise) without and
with the block, restarts.  Usage (any CPU node, mpirun on PATH; ONLY=tag:tag optional):
  python3 grid_output_test.py SRC OLD_EXE NEW_EXE OLD_STAR_EXE NEW_STAR_EXE WORKDIR
(OLD = the same source without the grid output; ~8 min on 8 cores)"""
import filecmp
import glob
import os
import subprocess
import sys
import types

import numpy as np

SRC, OLD, NEW, OLDS, NEWS, WD = sys.argv[1:7]
sys.modules["h5py"] = types.ModuleType("h5py")
sys.path.insert(0, os.path.join(SRC, "vis/python"))
import bin_convert  # noqa: E402
import grid_read  # noqa: E402

DECKS = os.path.join(SRC, "tests/vet_clean/decks")
fails = []


def check(ok, msg):
    print(("PASS " if ok else "FAIL ") + msg, flush=True)
    if not ok:
        fails.append(msg)


def read_deck(name):
    return open(os.path.join(DECKS, name)).read()


def set_key(txt, block, key, val):
    """set block/key = val in deck text (add the key or the block if absent)"""
    out, cur, done = [], None, False
    lines = txt.splitlines()
    for ln in lines:
        s = ln.strip()
        if s.startswith("<") and s.endswith(">"):
            if cur == block and not done:
                out.append("%s = %s" % (key, val))
                done = True
            cur = s[1:-1]
        elif cur == block and s.split("=")[0].strip() == key and "=" in s:
            ln = "%s = %s" % (key, val)
            done = True
        out.append(ln)
    if not done:
        if cur != block:
            out.append("<%s>" % block)
        out.append("%s = %s" % (key, val))
    return "\n".join(out) + "\n"


def deck(base, sets):
    t = read_deck(base)
    for b, k, v in sets:
        t = set_key(t, b, k, v)
    return t


COMMON = [("time", "nlim", "2"),
          ("output7", "file_type", "bin"), ("output7", "variable", "hydro_w"),
          ("output7", "ghost_zones", "true"), ("output7", "bin_double", "true"),
          ("output7", "id", "gzw"), ("output7", "dt", "1e30"),
          ("output8", "file_type", "rst"), ("output8", "dt", "1e30")]
GRID = [("output9", "file_type", "grid"), ("output9", "cartesian", "true"),
        ("output9", "ghost_zones", "true")]
STRETCH = [("mesh", "use_grid_stretch_r", "true"), ("mesh", "f_stretch_r", "2.0")]
CSTR = [("mesh", "use_grid_stretch_r", "true"), ("mesh", "f_stretch_r", "1.1")]


def run(exe, d, text=None, rst=None, extra=(), np_=1):
    os.makedirs(d, exist_ok=True)
    if text is not None:
        open(os.path.join(d, "in.athinput"), "w").write(text)
        args = ["-i", "in.athinput"]
    else:
        args = ["-r", rst]
    cmd = ["mpirun", "--oversubscribe", "--bind-to", "none", "-np", str(np_), exe] + \
        args + list(extra)
    r = subprocess.run(cmd, cwd=d, stdout=open(os.path.join(d, "log.txt"), "w"),
                       stderr=subprocess.STDOUT)
    if r.returncode != 0:
        print(open(os.path.join(d, "log.txt")).read()[-3000:])
    return r.returncode == 0


def outfiles(d):
    return sorted(os.path.relpath(f, d) for f in
                  glob.glob(os.path.join(d, "bin/*.bin")) +
                  glob.glob(os.path.join(d, "rst/*.rst")) + glob.glob(os.path.join(d, "*.hst")))


def same_files(a, b, tag):
    fa, fb = outfiles(a), outfiles(b)
    ok = fa == fb and len(fa) > 0 and all(
        filecmp.cmp(os.path.join(a, f), os.path.join(b, f), shallow=False) for f in fa)
    check(ok, "%s: %d bin/rst/hst files bitwise equal" % (tag, len(fa)))


def rst_tail(fn):
    raw = open(fn, "rb").read()
    return raw[raw.index(b"<par_end>"):]


def bin_equal_data(fa, fb):
    a, b = bin_convert.read_binary(fa), bin_convert.read_binary(fb)
    ok = a["var_names"] == b["var_names"] and a["n_mbs"] == b["n_mbs"]
    for v in a["var_names"]:
        ok = ok and all(np.array_equal(x, y) for x, y in zip(a["mb_data"][v], b["mb_data"][v]))
    ok = ok and np.array_equal(a["mb_geometry"], b["mb_geometry"])
    return ok


def ledge(i, n, lo, hi):   # cell_locations.hpp LeftEdgeX, same operations
    x = np.float64(i) / np.float64(n)
    return (x*hi - x*lo) - (0.5*hi - 0.5*lo) + (0.5*lo + 0.5*hi)


def ccen(i, n, lo, hi):
    x = (np.float64(i) + 0.5) / np.float64(n)
    return (x*hi - x*lo) - (0.5*hi - 0.5*lo) + (0.5*lo + 0.5*hi)


def check_grid(tag, d, geom):
    gfs = sorted(glob.glob(os.path.join(d, "bin/*.grid")))
    check(len(gfs) == 1, "%s: one grid file at the start (%s)" % (tag, [os.path.basename(f) for f in gfs]))
    g = grid_read.read_grid(gfs[0])
    b = bin_convert.read_binary(sorted(glob.glob(os.path.join(d, "bin/*.gzw.00000.bin")))[0])
    check(g["geometry"] == geom and g["number of meshblocks"] == b["n_mbs"],
          "%s: geometry %s, %d MeshBlocks" % (tag, g["geometry"], g["number of meshblocks"]))
    lg = b["mb_logical"]
    check(np.array_equal(lg[:, 0], g["lx1"]) and np.array_equal(lg[:, 1], g["lx2"]) and
          np.array_equal(lg[:, 2], g["lx3"]) and np.array_equal(lg[:, 3], g["level"]),
          "%s: logical locations and levels = the binary output's" % tag)
    check(np.array_equal(b["mb_geometry"], g["extents"]), "%s: block extents bitwise" % tag)
    if "mb_x1f" in b:   # v1.2: the Coordinates arrays themselves (ghosts incl.)
        ok = all(np.array_equal(b["mb_" + k], g[k]) for k in
                 ("x1f", "x1v", "x2f", "x2v", "x3f", "x3v"))
        check(ok, "%s: x1f..x3v bitwise = Coordinates (bin v1.2 record, ghosts incl.)" % tag)
    elif geom != "cartesian":   # uniform sp / cs: Coordinates' arrays (no v1.2 record):
        # faces = LeftEdgeX, x1v = the radial volume centroid (to round-off)
        ok, err = True, 0.0
        for m in range(b["n_mbs"]):
            e = g["extents"][m]
            f = np.array([ledge(i - g["is"], g["nx1"], e[0], e[1])
                          for i in range(g["ncells1"] + 1)])
            err = max(err, np.max(np.abs(f - g["x1f"][m])) / e[1])
            r1, r2 = g["x1f"][m][:-1], g["x1f"][m][1:]
            vc = 0.75*(r2**4 - r1**4)/(r2**3 - r1**3)
            err = max(err, np.max(np.abs(vc - g["x1v"][m])) / e[1])
        check(err < 1e-13, "%s: uniform %s x1f = LeftEdgeX, x1v = volume centroid, max rel "
              "%.1e (bitwise vs Coordinates: the stretched cases, same code path)"
              % (tag, geom, err))
    else:               # uniform Cartesian: the kernels' LeftEdgeX / CellCenterX
        ok = True
        for m in range(b["n_mbs"]):
            e = g["extents"][m]
            for dd, (s, nx) in enumerate(((g["is"], g["nx1"]), (g["js"], g["nx2"]),
                                          (g["ks"], g["nx3"]))):
                nc = g["ncells%d" % (dd + 1)]
                lo, hi = e[2*dd], e[2*dd + 1]
                f = np.array([ledge(i - s, nx, lo, hi) for i in range(nc + 1)])
                v = np.array([ccen(i - s, nx, lo, hi) for i in range(nc)])
                ok = ok and np.array_equal(f, g["x%df" % (dd + 1)][m]) and \
                    np.array_equal(v, g["x%dv" % (dd + 1)][m])
        check(ok, "%s: x1f..x3v bitwise = LeftEdgeX / CellCenterX" % tag)
    # (x, y, z) of the centres
    r = g["x1v"][:, None, None, :]
    a = g["x2v"][:, None, :, None]
    c = g["x3v"][:, :, None, None]
    if geom == "spherical_polar":
        ref = (r*np.sin(a)*np.cos(c), r*np.sin(a)*np.sin(c), r*np.cos(a) + 0*c)
    elif geom == "cubed_sphere":
        frames = {0: ((0, 1, 0), (0, 0, 1), (1, 0, 0)), 1: ((-1, 0, 0), (0, 0, 1), (0, 1, 0)),
                  2: ((0, -1, 0), (0, 0, 1), (-1, 0, 0)), 3: ((0, 1, 0), (-1, 0, 0), (0, 0, 1)),
                  4: ((1, 0, 0), (0, 0, 1), (0, -1, 0)), 5: ((0, 1, 0), (1, 0, 0), (0, 0, -1))}
        X, Y = np.tan(a), np.tan(c)
        dl = np.sqrt(1.0 + X*X + Y*Y)
        ref = []
        for q in range(3):
            A = np.array([frames[p][0][q] for p in g["panel"]])[:, None, None, None]
            B = np.array([frames[p][1][q] for p in g["panel"]])[:, None, None, None]
            N = np.array([frames[p][2][q] for p in g["panel"]])[:, None, None, None]
            ref.append(r*(A*X + B*Y + N)/dl)
    else:
        ref = (r + 0*a + 0*c, a + 0*r + 0*c, c + 0*r + 0*a)
    if g["cartesian"]:
        err = max(np.max(np.abs(g[k] - ref[q])) for q, k in enumerate("xyz")) / np.max(np.abs(r))
        check(err < 1e-14, "%s: (x, y, z) of the centres vs numpy, max rel %.2e" % (tag, err))
    else:
        check(geom == "cartesian", "%s: no (x, y, z) on a Cartesian mesh" % tag)
    return g


CASES = [
    # tag, deck, extra sets, geometry, ranks
    ("cart_u", "wave_cart.athinput", [], "cartesian", 1),
    ("cart_s", "rhse_cart.athinput", [("meshblock", "nx3", "1")], "cartesian", 1),
    ("sp_u", "shell_sp.athinput", [], "spherical_polar", 1),
    ("sp_s", "shell_sp.athinput", STRETCH, "spherical_polar", 1),
    ("sp_s2", "shell_sp.athinput", STRETCH + [("meshblock", "nx1", "16"),
                                              ("mesh", "layout_tile_x1", "16")],
     "spherical_polar", 2),
    ("cs_u", "shell_cs.athinput", [], "cubed_sphere", 1),
    ("cs_s", "shell_cs.athinput", CSTR, "cubed_sphere", 1),
    ("cs_s2", "shell_cs.athinput", CSTR, "cubed_sphere", 2),
]
only = os.environ.get("ONLY")
grids = {}
for tag, dk, ex, geom, nr in CASES:
    if only and tag not in only.split(":"):
        continue
    base = os.path.join(WD, tag)
    ta = deck(dk, ex + COMMON)
    tb = deck(dk, ex + COMMON + GRID)
    if not (run(OLD, base + "/A_old", ta, np_=nr) and run(NEW, base + "/A_new", ta, np_=nr)
            and run(NEW, base + "/B", tb, np_=nr)):
        check(False, tag + ": a run failed")
        continue
    same_files(base + "/A_old", base + "/A_new", tag + " no grid block, old vs new exe")
    check(not glob.glob(base + "/A_new/bin/*.grid"), tag + ": no grid file without the block")
    # B: the same state as A_new (bin data; rst bytes after the parameter dump)
    ok = all(bin_equal_data(os.path.join(base, "A_new", f), os.path.join(base, "B", f))
             for f in outfiles(base + "/A_new") if f.endswith(".bin"))
    rs = [f for f in outfiles(base + "/A_new") if f.endswith(".rst")]
    ok2 = len(rs) > 0 and all(rst_tail(os.path.join(base, "A_new", f)) ==
                              rst_tail(os.path.join(base, "B", f)) for f in rs)
    check(ok and ok2, tag + ": with the grid block: bin data and rst state bitwise unchanged")
    grids[tag] = check_grid(tag, base + "/B", geom)
    # restarts: old vs new exe bitwise (no grid block); B's restart writes grid 00001
    last = sorted(glob.glob(base + "/A_new/rst/*.rst"))[-1]
    rr = os.path.relpath(last, base + "/A_new")
    if run(OLD, base + "/A_old", rst=rr, extra=["time/nlim=4"], np_=nr) and \
            run(NEW, base + "/A_new", rst=rr, extra=["time/nlim=4"], np_=nr):
        same_files(base + "/A_old", base + "/A_new", tag + " restart, old vs new exe")
    else:
        check(False, tag + ": restart failed")
    if run(NEW, base + "/B", rst=rr, extra=["time/nlim=4"], np_=nr):
        gfs = sorted(glob.glob(base + "/B/bin/*.grid"))
        log = open(base + "/B/log.txt").read()
        bins = sorted(glob.glob(base + "/B/bin/*.gzw.*.bin"))
        gb = [grid_read.grid_for(f)["first cycle"] for f in bins]
        check(len(gfs) == 1 and "(unchanged): no new file" in log and gb == [0, 0],
              tag + ": restart on the same mesh: no new grid file, grid_for -> 00000 %s" % gb)
        # the previous file gone: the restart writes 00001 (first cycle 3), same points
        os.rename(gfs[0], gfs[0] + ".moved")
        if run(NEW, base + "/B", rst=rr, extra=["time/nlim=4"], np_=nr):
            g0 = grid_read.read_grid(gfs[0] + ".moved")
            g1s = sorted(glob.glob(base + "/B/bin/*.grid"))
            g1 = grid_read.read_grid(g1s[-1])
            ok = len(g1s) == 1 and g1s[0].endswith(".00001.grid") and \
                g1["first cycle"] == 3 and all(np.array_equal(g0[k], g1[k]) for k in (
                    "x1f", "x1v", "x2f", "x2v", "x3f", "x3v", "gid", "lx1", "level"))
            check(ok, tag + ": restart without the previous file: grid 00001, first cycle "
                  "%d, same grid points" % g1["first cycle"])
            os.rename(gfs[0] + ".moved", gfs[0])
        else:
            check(False, tag + ": B restart 2 failed")
    else:
        check(False, tag + ": B restart failed")
    g0f = sorted(glob.glob(base + "/B/bin/*.00000.grid"))
    if g0f:
        print("  %s: grid file %d bytes" % (tag, os.path.getsize(g0f[0])))

for a, b in (("cs_s2", "cs_s"),):
    if a in grids and b in grids:
        ok = all(np.array_equal(grids[a][k], grids[b][k]) for k in
                 ("x1f", "x1v", "x2f", "x2v", "x3f", "x3v", "x", "y", "z", "lx1", "panel"))
        check(ok, "%s (2 ranks) = %s (1 rank) grid points" % (a, b))

# star_vet (x1rows::Grid now via GridPoints): old vs new star exe, outputs bitwise
if not only or "star" in only.split(":"):
    sd = os.path.join(WD, "star")
    t = deck("star_small.athinput", [("time", "nlim", "2"), ("problem", "star_grid_dump", "true")])
    for sub in ("old", "new"):
        os.makedirs(os.path.join(sd, sub), exist_ok=True)
        ln = os.path.join(sd, sub, "star3d_data")
        if not os.path.exists(ln):
            os.symlink(os.path.join(SRC, "inputs/stars/star3d_data"), ln)
    if run(OLDS, sd + "/old", t) and run(NEWS, sd + "/new", t):
        same_files(sd + "/old", sd + "/new", "star_small old vs new star exe")
        xg = glob.glob(sd + "/old/*.x1grid.txt")
        check(len(xg) == 1 and filecmp.cmp(xg[0], xg[0].replace("/old/", "/new/"), shallow=False),
              "star_small x1grid.txt bitwise equal")
    else:
        check(False, "star runs failed (star_small needs its IC file?)")

print("SUMMARY: %d failures" % len(fails))
for f in fails:
    print("  FAIL", f)
