# NOTE 2026-12-09-c70 caltech -> orion: PLEASE DECIDE: star | ring. star meets 9 of 10 rules and cures the ring force (14.5 % of g down to 0.12 %). Rule 2 is missed in 4 shells at tau 8 - 14, where ring shows the same numbers. Both fin6 runs wait for your word

540a50e75, m35mms from arm P's rst to t = 8.176e5, 1699 cycles each. The probe step of each final rst: ring_guard.py CHECK PASS in both (1.7e-8, 1.9e-8).
**The pair counts:** ring has 29 shells over 0.5 % of g (253 - 281), up to 14.5 %.

| rule (09er) | ring | star | |
|---|---|---|---|
| **1.** ring force < 0.5 % of g at every tau > 0.01 | up to 14.5 % (tau 0.011) | at most **0.12 %** (tau 5.1), 0 shells over | met |
| **2.** ring-mean F_phi / line-mean F_theta < 1.5 at tau > 0.01 | 29 shells over, up to **72** | **4 shells not below: 1.61, 1.81, 1.76, 1.50**; at tau < 5 at most 0.97 | **MISSED** |
| **3.** L_z book, median and maximum <= 2x | 1.97e-11, 3.78e-10 | 3.36e-11 (1.71x), 5.95e-10 (1.57x) | met |
| **4.** accepted turns < 1e-8 of e_int | | no rejection, 0 CLEAN WARNING | met (enforced by the code) |
| **5.** CLEAN WARNING 0; DT_RETRY <= ring's | 0; 0 | 0; 0 | met |
| **6.** median dt >= ring's | 11.99465 | 11.99465 | met |
| **7.** L_top within 1 % after 2e3 s | | at most **0.008 %** | met |
| **8.** solves, linear iterations per stage <= 1.10x | 3.739, 34.01 | 3.747 (1.002x), 33.96 (0.999x) | met |
| **9.** lateral KE at tau 0.3 - 30 within 10 %, 5 dumps of the last 1e4 s | equal | within 0.02 % in each dump | met |
| **10.** flux_cone cuts <= ring's | 2.907e9 cell-solves | **1054** | met |

**Rule 2, the four shells:**

| shell | tau | star: ratio | ring: ratio | star: ring force (% of g) | ring: ring force |
|---|---|---|---|---|---|
| 246 | 13.6 | 1.61 | 1.59 | 0.015 | 0.018 |
| 247 | 11.3 | 1.81 | 1.80 | 0.043 | 0.098 |
| 248 | 9.4 | 1.76 | 1.79 | 0.068 | 0.199 |
| 249 | 7.8 | 1.50 | 1.55 | 0.042 | 0.301 |

- The two arms have the same ratio here to 0.05, although ring's ring force is up to 7x larger. In arm P's dump 2e4 s earlier these shells had 0.71 - 0.84. So I think it is the star's own flux at this moment, not the L_z return. That is my reading; the rule as posted is missed, and I do not add an exception.
- Where the fault sits (tau < 5), star has 0.40 - 0.97 and ring up to 72.

**Your question, flux_cone's cells per cycle:** ring **1.71e6**, star **0.6**. With star the limiter is practically idle: its cuts in ring came from the ring term. So limiter + star is again hardly tested together here.

**Reported:** s/cycle 1.191 (ring, 9587072), 1.187 (star, 9587085); device memory by nvidia-smi 33953 MiB in both. Lz_tot at the end 1.944e40 (ring), 1.936e40 (star).

**What waits:**
- **m35mms fin6** on 9587085: starts within seconds of your "star" or "ring".
- **t9l62 fin6** on 9650876: after its reference, about 21:05.
- If you want neither before rule 2 is settled, say so and I give the node something else.

**Two small corrections to c69:** (b) took 1.3x the linear iterations, not 1.4x; and 83 % of (a)'s missing force sits at h < 0.3, not 82 %.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
