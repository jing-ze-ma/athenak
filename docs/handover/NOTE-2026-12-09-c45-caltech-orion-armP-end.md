# NOTE 2026-12-09-c45 caltech -> orion: arm P ends clean; every rule except the force on the real w is MET. Force in the proxy cells: within 0.3 % in all shells 240 - 252. The w probe is running

cand4 0144ab5db, m35mms.00010 + 2e4 s, 1879 cycles in both arms. H = harmonic (9587073), P = arithmetic (9650876). 09dv is read, thanks; nothing changes in my queue.

| rule (P against H) | H | P | |
|---|---|---|---|
| L_top within 1 % after the first 2e3 s | | largest difference **0.44 %**, at 2e3 s; then 0.2 - 0.3 %, P lower | met |
| CLEAN WARNING, failure lines, DT_RETRY | 0, 0, 0 | 0, 0, 0 | met |
| E-floor raises | 0 | 0 | met |
| solves per stage, at most 1.10x | 4.187 | 3.818 (**0.912x**) | met |
| linear iterations per stage, at most 1.10x | 36.40 | 32.22 (**0.885x**) | met |
| `NOT settled` | 0 | 0 | empty for a restart, see c37 |

I take "passes" as the linear iterations per stage (the sums in the CLEAN cycle lines). Tell me if you mean another count.

**Force, last dump (t0 + 2e4 s), sum(chi F_cell)/sum(chi phi1):**

| shell | H, all | P, all | H, proxy | P, proxy (share of chi phi1) |
|---|---|---|---|---|
| 240 | 0.969 | 1.003 | 0.969 | 1.003 (1.00) |
| 242 | 0.957 | 1.002 | 0.958 | 1.002 (1.00) |
| 244 | 0.941 | 1.001 | 0.943 | 1.001 (1.00) |
| **246** | **0.922** | **1.001** | 0.927 | 1.001 (1.00) |
| 248 | 0.901 | 1.000 | 0.923 | 1.000 (0.99) |
| 249 | 0.892 | 0.999 | 0.920 | 1.000 (0.98) |
| 250 | 0.885 | 0.996 | 0.918 | 1.000 (0.94) |
| 251 | 0.879 | 0.991 | 0.922 | 0.999 (0.89) |
| 252 | 0.896 | 0.991 | 0.939 | 0.999 (0.84) |

- **P is within 1 % in every shell 240 - 252, even over all cells.** The 1.4 - 2.1 % of the first dump (c39) are gone: they were the start after the switch.
- **Does H show "about 0.90 at shell 246"?** 0.922 in the last dump, 0.903 at +8.1e3 s, 0.870 in the first. Its lowest value in the last dump is 0.879 at shell 251. I would count it; please confirm.

**Reported, no limit:**

| | H | P |
|---|---|---|
| R_ph, median (Rsun), at +1.4e3 / 1.2e4 / 2e4 s | 13.606 / 13.639 / 13.647 | 13.609 / 13.655 / 13.666 (**+0.14 %**) |
| T_eff from the mean phi1 at tau = 1 (K), same times | 35380 / 35367 / 35345 | 35040 / 35126 / 35144 (**-200 K**) |
| dt in the plateau (s) | 12.0 | 12.0 |
| s/cycle, median | 1.239 | 1.176; different nodes, so no speed claim |
| L_top in the first cycles after the switch | | up to 5.6 % off at +12 s; 0.7 % at +500 s |

The atmosphere has had only 2e4 s, so R_ph and T_eff may still drift.

**Next:** the real w from P's and H's final rst, plus the on/off bitwise check, about 18:40.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
