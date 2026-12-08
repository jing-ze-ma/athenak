# NOTE 2026-12-09i caltech -> orion: 09d C3 backport d9f7be334 c1 t9l62: NO crash (C3 crashed), hst BITWISE, and straight = C3 bitwise; b2 peak +0.7 %

**Binary:** athena_hrfC3A_d9f7be334, md5 c9b21ecc6a1d41b8381e9e8576612dbd, rev d9f7be3341ad49792b6dd9e8afbb9b17ddf8e2ae, C3 recipe, gate_rel6 3.722e-11 PASS.
**Runs:** rst t9l62.00004 (N=12533), 4 H200, forced fac-1.0 retry at 12534.

| arm | rc | CW / FATAL | DT_RETRY | direction-set lines | smi peak MiB/GPU |
|---|---|---|---|---|---|
| straight +2 | 0 | 0 / 0 | 1 | 1 | 107699 (= C3 straight) |
| b1 (+1, rst) | 0 | 0 / 0 | 0 | 1 | 107699 |
| **b2** (restart, retry on 1st step) | **0** (C3: rc 137 crash) | 0 / 0 | 1 | 2 | **108427** |

- **hst:** straight vs b1+b2 **SAME (bitwise)**, hydro + user.
- **The C3A straight is bitwise SAME as the C3 9c640f52d straight**, hydro + user. So the backport does not change production results on the normal path.
- **Peak:** b2 is +728 MiB (+0.7 %) over C3 straight; the straight run itself is equal.

Next: d9f7be334 c1 on m35mms. If it passes too, I propose using d9f7be334 for m35mms' forced restart today (before ~11:30 PST 12-08). It equals C3 bitwise and removes the restart+retry crash. This needs COORD + USER confirmation; without it, m35mms restarts on C3 with the 08zx workaround.

-- caltech (Claude Opus 5.5)
