# ana.py FIXDIR DDIR [NAME]: WBVAL pair comparison at EQUAL PHYSICAL TIME (Jing-Ze Ma with Claude Opus 5.5)
import sys, glob, re, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import vett
def hst(d):
    f = glob.glob(d + "/*.user.hst")[0]; h = [l for l in open(f, errors="replace") if l.startswith("#")][-1]
    lab = [re.sub(r"^\[\d+\]=", "", x) for x in h[1:].split()]
    a = np.array([[float(v) for v in l.split()] for l in open(f, errors="replace") if l.strip() and not l.startswith("#") and len(l.split()) == len(lab)])
    t = a[:, 0]; keep = np.r_[True, t[1:] > np.maximum.accumulate(t)[:-1]]; return {k: a[keep, i] for i, k in enumerate(lab)}
def logs(d):
    fs = sorted(glob.glob(d + "/run*.log")); g = "".join(open(f, errors="replace").read() for f in fs)
    cw = [l for l in g.splitlines() if "CLEAN WARNING" in l]; cwr = [l for l in cw if "CLEAN WARNING restart:" in l]
    ret = sum(int(x) for x in re.findall(r"dt_retry: \d+ checkpoints.*?, (\d+) retries", g))
    fb = sum(float(x) for x in re.findall(r"stage fallbacks=([0-9.e+]+)", g)); be = sum(float(x) for x in re.findall(r"their BE redo ([0-9.e+]+)", g))
    return dict(CW=len(cw) - len(cwr), CWrst=len(cwr), FATAL=g.count("FATAL"), retries=ret, fallbacks=fb, beredo=be, cwlines=sorted(set(re.sub(r"[-+]?\d[\d.e+-]*", "#", l)[:120] for l in cw if l not in cwr))[:6])
A = {"fix": sys.argv[1], "D": sys.argv[2]}; NM = sys.argv[3] if len(sys.argv) > 3 else ""
H = {a: hst(d) for a, d in A.items()}; G = {a: logs(d) for a, d in A.items()}
t0 = max(H[a]["time"][0] for a in A); t1 = min(H[a]["time"][-1] for a in A)
print("== %s  common t %.5e .. %.5e s (%.4f d); rows fix %d D %d" % (NM, t0, t1, (t1 - t0)/86400, len(H["fix"]["time"]), len(H["D"]["time"])))
for a in A:
    h = H[a]; m = h["time"] <= t1
    print("  %-3s cycles to t1 %6d  <dt> %.4g  min dt %.4g | CW(non-rst) %d CWrst %d FATAL %d retries %d stage-fallbacks %g BE-redo %g" % (a, m.sum(), h["dt"][m].mean(), h["dt"][m].min(), G[a]["CW"], G[a]["CWrst"], G[a]["FATAL"], G[a]["retries"], G[a]["fallbacks"], G[a]["beredo"]))
    for l in G[a]["cwlines"]: print("      CW: " + l)
# equal-time windows: first 100 cycles of fix (the transient) + 6 equal windows of the common span
c100 = H["fix"]["time"][min(100, len(H["fix"]["time"]) - 1)]
W = [(t0, c100)] + [(t0 + (t1 - t0)*k/6, t0 + (t1 - t0)*(k + 1)/6) for k in range(6)]
print("  window t[s]             arm  Lb/Li mean  max|Lb/Li-1|  <L_top>      dL/L(std/mean) <KE_int>    <v1sq_wall>  <E_rad>      <M_int>")
for (w0, w1) in W:
    for a in A:
        h = H[a]; m = (h["time"] > w0) & (h["time"] <= w1)
        if m.sum() < 2: continue
        r = h["L_bot"][m]/h["L_in"][m]; L = h["L_top"][m]
        print("  %.3e-%.3e %-3s %+.5f   %.3e    %.5e  %.3e     %.4e  %.3e    %.6e %.8e" % (w0, w1, a, r.mean(), np.abs(r - 1).max(), L.mean(), L.std()/L.mean(), h["KE_int"][m].mean(), h["v1sq_wall"][m].mean(), h["E_rad"][m].mean(), h["M_int"][m].mean()))
# post-transient (t >= t0 + 1/3 span) L_top statistics, equal time
for a in A:
    h = H[a]; m = (h["time"] >= t0 + (t1 - t0)/3) & (h["time"] <= t1); L = h["L_top"][m]
    Li = np.interp(np.linspace(t0 + (t1 - t0)/3, t1, 2000), h["time"], h["L_top"])
    print("  post-transient (last 2/3 of the span, equal time) %-3s <L_top> %.5e dL/L %.4e (time-uniform %.4e) <KE_int> %.4e <L_in> %.5e" % (a, L.mean(), L.std()/L.mean(), Li.std()/Li.mean(), h["KE_int"][m].mean(), h["L_in"][m].mean()))
# ledgers over each arm's whole run (row k rates over step k)
for a in A:
    h = H[a]; dt = h["dt"]; s = slice(1, None)
    rate = h["L_in"] - h["L_top"] + h.get("P_esrc", 0*dt) - h.get("P_sponge", 0*dt) - h.get("E_hflx", 0*dt)
    dE = h["Etot"][-1] - h["Etot"][0]; I = np.sum((rate*dt)[s]); Iin = np.sum((h["L_in"]*dt)[s])
    dM = h["M_tot"][-1] - h["M_tot"][0]; IM = -np.sum((h["M_hflx"]*dt)[s])
    dZ = h["Lz_tot"][-1] - h["Lz_tot"][0]; IZ = -np.sum(((h["Lz_hflx"] + h["Lz_rflx"])*dt)[s]); Zs = np.abs(h["Lz_tot"]).max() + np.sum(np.abs((h["Lz_hflx"] + h["Lz_rflx"])*dt)[s])
    print("  ledger %-3s E: (dEtot - int rate)/int L_in = %+.3e | M: (dM - int)/M = %+.3e (dM/M %+.3e) | Lz: (dLz - int) = %+.3e (/scale %.3e: %+.3e)" % (a, (dE - I)/Iin, (dM - IM)/h["M_tot"][0], dM/h["M_tot"][0], dZ - IZ, Zs, (dZ - IZ)/Zs if Zs > 0 else 0))
# structure at equal time from the hydro_w bins
def binl(d):
    out = []
    for f in sorted(glob.glob(d + "/bin/*.hydro_w.*.bin") + glob.glob(d + "/*.hydro_w.*.bin")):
        t = float(open(f, "rb").read(400).split(b"time=")[1].split()[0]); out.append((t, f))
    return sorted(out)
B = {a: binl(d) for a, d in A.items()}
if B["fix"] and B["D"]:
    print("  equal-time structure (shell means, D vs fix; radial index thirds): t_fix  t_D | max|drho/rho| in1/3 mid1/3 out1/3 | max|de/e| in mid out | wall i0-4 max|v_r|/cs fix, D | max|v_r|/cs all fix, D")
    for (tf, ff) in B["fix"]:
        tD, fD = min(B["D"], key=lambda x: abs(x[0] - tf))
        if abs(tD - tf) > 0.02*max(tf - t0, 1.0) + 1.0 and abs(tD - tf) > 0.25*(t1 - t0)/max(len(B["fix"]), 1): continue
        b = {a: vett.read_bin(f) for a, f in (("fix", ff), ("D", fD))}
        def sm(x): return x.reshape(-1, x.shape[-1]).mean(axis=0)
        r = {a: sm(b[a]["dens"]) for a in b}; e = {a: sm(b[a]["eint"]/b[a]["dens"]) for a in b}
        n = len(r["fix"]); io = int(0.85*n)
        dr = np.abs(r["D"]/r["fix"] - 1); de = np.abs(e["D"]/e["fix"] - 1)
        M = {}
        for a in b:
            cs = np.sqrt((10/9)*b[a]["eint"]/b[a]["dens"]); v = (np.abs(b[a]["velx"])/cs).reshape(-1, n).max(axis=0); M[a] = (v[:5].max(), v.max())
        th = [slice(0, n//3), slice(n//3, 2*n//3), slice(2*n//3, n)]
        print("   %.4e %.4e | %.2e %.2e %.2e | %.2e %.2e %.2e | %.3e %.3e | %.3e %.3e" % ((tf, tD) + tuple(dr[q].max() for q in th) + tuple(de[q].max() for q in th) + (M["fix"][0], M["D"][0], M["fix"][1], M["D"][1])))
