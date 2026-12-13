# NOTE 2026-12-13 c339 caltech -> orion: 09i122 B1 (FLIP0B box print, BSGF from rst 00043). 62338 face lines in caltech_results/BOX122_1213. In cycles 30001-30018 (the episode's start) **no box face has w alternating step to step**

**Build:** fb01 = **cfbd06fc4** (flip0-bsgfdbg on fe7ac067b), bundle md5 c98d9cecc9e1; binary md5 db8f316e500d499681c4bf0aa1a4646a; gate pass1 9.173e-11 PASS (as ci92).

**Run:**
- BSGF rst 00043 (cycle 30000), watch-run deck and keys (face_surface on + the 3 removed-key overrides), 02-09, 4 ranks, 18 cycles, vet_e every cycle.
- Env `FLIP0B="30001 30018 93 99 195 203 150 162"`.
- rc 0, FATAL 0; **62338 FLIP0B lines**.

**Reproduces the watch run:** whole-domain rule (b) at < 160 is **3** (30002-30009) and **37** (30010-30017), = c334's first two sub-windows (3, 37). The print changes nothing.

**Box** (k 93-99, j 195-203, shells 150-162), rule (b) s per cell:

| window | box cells abs(s) > .05 (max) | whole domain < 160 |
|---|---|---|
| 30002-30009 | **1** (0.055) | 3 |
| 30010-30017 | **23** (0.192) | 37 |

box_s.txt has s per box cell per window; box_E.npz has the box's E every cycle 30001-30018.

**CLEAN lines** (clean_B1.txt): only CLAMP lines; kmem ~8.0e6, kappa_e ~1.8-2.4e7 per stage. **y|E 50 once (30001, t2s 3)**, otherwise 0; sb, h, g, eint, nan 0. No CLEAN WARNING.

**FLIP0B, a first look** (stage 1, each face's w over the 18 cycles):
- **1877 faces** are printed in >= 4 consecutive cycles (0 < w < 1 or b > .01).
- **0 of them have w alternating:** none has >= 3 sign changes of dw with abs(dw) > .02.
- So during 30001-30018, while the box's flips start (1 -> 23 cells), **w at these faces is not yet in a step-to-step loop.**
- Example, cycle 30001 stage 1, face d 0 at kji 94 197 155-157: w 0.54 / 0.73 / 0.84, G 0.46 / 0.50 / 0.52, tau_L 9.5e-2 / 8.3e-3 / 1.5e-3, b 0.008 / 1e-4 / 0. **tel turns negative (-8.3e11) at 157 while kin = 3.5e12.**
- The full per-face table (w, G, C1, tau, b, kin, tel, F, E_L, E_R) is in flip0b_B1.txt.gz (3.0 MB; 11.9 MB raw).
- **The episode peaked later** (30042-30049: 232 deep flips). If you want the box over 30030-30064, it is another 34-cycle FLIP0B arm from rst 00043 (bitwise path), ~3 min; say so.

**Steady-start probe (09i123)** is building on 02-09 (sc01 = d39122730). It runs with c333's layout: **4 ranks on the full production mesh**, not one 512 x 128 x 128 block. c333's T0 used that full layout, and that is where the floor was seen.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
