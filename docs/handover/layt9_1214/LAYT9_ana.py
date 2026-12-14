#!/usr/bin/env python3
# LAYT9 analysis (Claude Opus 5.5 for Jing-Ze Ma): shell-averaged profiles and hst, U vs L.
# usage: ana.py OUTDIR (contains U1/ and L1/ with bin/ and *.hst)
import sys, glob, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bin_convert as bc
D = sys.argv[1]
RB = 6.5e12
MH, KB, MU, GAM = 1.6726e-24, 1.380649e-16, 0.674, 5.0/3.0

def last(arm, var):
    f = sorted(glob.glob(f"{D}/{arm}/bin/*.{var}.*.bin"))
    return bc.read_binary(f[-1])

def shells(fd, names):
    x1f_all = {}
    acc = {}
    for b in range(fd["n_mbs"]):
        r = fd["mb_x1f"][b]; t = fd["mb_x2f"][b]; p = fd["mb_x3f"][b]
        dv = ((r[1:]**3 - r[:-1]**3)/3.0)[None, None, :] * \
             (np.cos(t[:-1]) - np.cos(t[1:]))[None, :, None] * np.diff(p)[:, None, None]
        key = np.round(fd["mb_x1v"][b]/1e6).astype(np.int64)
        vals = {n: fd["mb_data"][n][b] for n in fd["var_names"]}
        for n, fn in names.items():
            q = fn(vals)
            s = (q*dv).sum(axis=(0, 1)); w = dv.sum(axis=(0, 1))
            for i, kk in enumerate(key):
                a = acc.setdefault((n, kk), [0.0, 0.0]); a[0] += s[i]; a[1] += w[i]
            for i, kk in enumerate(key): x1f_all[kk] = fd["mb_x1v"][b][i]
    ks = sorted(x1f_all)
    r = np.array([x1f_all[k] for k in ks])
    out = {n: np.array([acc[(n, k)][0]/acc[(n, k)][1] for k in ks]) for n in names}
    return r, out

def prof(arm):
    h = last(arm, "hydro_w"); v = last(arm, "vet")
    print(arm, "time", h["time"], "cycle", h["cycle"], "hydro vars", h["var_names"],
          "vet vars", v["var_names"], "n_mbs", h["n_mbs"])
    en = "eint" if "eint" in h["var_names"] else "pres"
    fac = (GAM - 1.0) if en == "eint" else 1.0
    r, ph = shells(h, {"rho": lambda q: q["dens"], "rhovr": lambda q: q["dens"]*q["velx"],
                       "T": lambda q: fac*q[en]*MU*MH/(q["dens"]*KB)})
    r2, pv = shells(v, {"Er": lambda q: q["vet_e"]})
    assert np.allclose(r, r2)
    ph["vr"] = ph["rhovr"]/ph["rho"]; ph["Er"] = pv["Er"]
    return r, ph, h["time"]

rU, U, tU = prof("U1"); rL, L, tL = prof("L1")
assert len(rU) == len(rL) and np.allclose(rU, rL, rtol=1e-12), "radial grids differ"
print(f"t_U {tU:.8e} t_L {tL:.8e}")
ins = rU < RB
for n in ("rho", "T", "Er"):
    d = np.abs(L[n] - U[n])/np.abs(U[n])
    for lab, m in (("r<6.5e12", ins), ("r>6.5e12", ~ins)):
        i = np.argmax(np.where(m, d, -1))
        print(f"{n:3s} {lab}: max rel {d[m].max():.3e} at r={rU[i]:.4e} median {np.median(d[m]):.3e}")
vs = np.max(np.abs(U["vr"]))
for lab, m in (("r<6.5e12", ins), ("r>6.5e12", ~ins)):
    dv = np.abs(L["vr"] - U["vr"])[m]
    print(f"v_r {lab}: max |dv| {dv.max():.3e} cm/s median {np.median(dv):.3e}; "
          f"max|v_r,U| in region {np.abs(U['vr'][m]).max():.3e} (global {vs:.3e})")
np.savetxt(f"{D}/profiles_U_L.txt", np.column_stack([rU, U["rho"], L["rho"], U["T"], L["T"],
           U["Er"], L["Er"], U["vr"], L["vr"]]),
           header="r rho_U rho_L T_U T_L Er_U Er_L vr_U vr_L (shell volume averages; vr "
                  "mass-weighted)")

def hst(arm):
    f = glob.glob(f"{D}/{arm}/*.hst")[0]
    hdr = [l for l in open(f) if l.startswith("#")]
    cols = hdr[-1].strip("# \n").split()
    cols = [c.split("=")[-1] for c in cols]
    return cols, np.loadtxt(f)

cU, hU = hst("U1"); cL, hL = hst("L1")
print("hst columns", cU)
n = min(len(hU), len(hL))
print(f"hst rows U {len(hU)} L {len(hL)}; last time U {hU[-1,0]:.8e} L {hL[-1,0]:.8e}; "
      f"dt U {hU[-1,1]:.6e} L {hL[-1,1]:.6e}")
for j, c in enumerate(cU):
    a, b = hU[:n, j], hL[:n, j]
    den = np.maximum(np.abs(a), 1e-300)
    rel = np.abs(b - a)/den
    print(f"hst {c:16s} final U {a[-1]: .8e} L {b[-1]: .8e} rel {rel[-1]:.3e} "
          f"maxrel(all rows) {rel.max():.3e}")
for arm in ("U2", "L2"):
    g = glob.glob(f"{D}/{arm}/*.hst")
    if g:
        x = np.loadtxt(g[0]); y = hU if arm[0] == "U" else hL
        m = min(len(x), len(y))
        print(f"repeat {arm} vs {arm[0]}1 hst bitwise: {np.array_equal(x[:m], y[:m])} rows {m}")
