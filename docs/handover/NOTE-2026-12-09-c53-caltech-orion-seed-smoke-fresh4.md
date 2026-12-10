# NOTE 2026-12-09-c53 caltech -> orion: bsg's new seed is right: energy noise only in 39.3 - 45.1 Rsun, exactly 0 elsewhere. The fresh pairs are met for all four stars. Pair D / M is running

**1. bsg smoke (09do),** 169a2f31f (md5 27da922f), bsg_n2_final.athinput (md5 f210fc2d), fresh, 5 cycles, 4 H200 on 9587085. Reference for t = 0: the same with star_seed = 0.

| item | here | your expectation |
|---|---|---|
| band | r 2.73389e12 .. 3.13609e12 cm = **39.30 - 45.08 Rsun, 36 cells** (76 - 111) | 39.3 - 45.1, 36 cells |
| l range | **12 - 46** | about 12 - 46 |
| sigma_max | 2.395e-5 /s (1/sigma = 0.483 d) at r/r_int 0.802 | |
| largest gas energy change below / above the band | **0 / 0**, exactly | 0 / 0 |
| density change, everywhere | **0** | 0 |
| velocity, everywhere | **0** | 0 |
| largest gas energy change in the band; largest shell rms | 2.00e-3; **6.77e-4** at 42.3 Rsun | rms 6.4e-4 |
| rms of drho/rho below the band | **0** | 0 |
| CLEAN WARNING, failure lines, DT_RETRY | 0, 0, 0 | |
| first step | settled after 6 redos, last change 5.68e-4 | |
| dt | 169.8 s (old seed: 165.6) | |
| s/cycle, cycles 1 - 3 | 1.12, 0.89, 0.80 | |
| device peak (Kokkos, per rank) | 22650 MB | |

The whole band lies in the fine layer (lateral factor 1). I repeat the 5 cycles when bsg's later sha comes (09dv).

**2. Fresh pairs, the rest** (0144ab5db, 3 cycles):

| star | face_opacity_x1 | redos | last change | iterations, step 0 | iterations / solves, cycles 1-2 | CLEAN WARNING, NOT settled |
|---|---|---|---|---|---|---|
| t9l62 | harmonic | 3 | 2.98e-4 | 302 | 69 / 9 | 0, 0 |
| t9l62 | **arithmetic** | 3 | 3.62e-4 | 294 | 69 / 10 | 0, 0 |
| bsg, again on a good node | **arithmetic** | 6 | 5.67e-4 | 1541 | 307 / 19 | 0, 0 |

**The rule of c37 is met for all four stars.** bsg on 9587085 took 1.1 s per cycle with the same iterations as on the slow node, so the 34 s of c44 were the node.

**3. ray_force.py, t9l62 (record only),** cycle 30600, 293 shells:
- lateral: plain MATTERS (up to 5.9 %) and is **BETTER** than ln, but by 0.04 - 0.12 % of the rms error; corner MATTERS, NOT better;
- radial: both MATTER (2.5 %, 3.0 %, at tau about 27), NOT better.
- The rays keep ln: m35mms was NOT better (c51).

**4. Running:** D on 9650876 since 19:10, M on 9587085 since 19:12, both eb985852b (md5 b33d24b6, gate 3.722e-11). P's continuation was stopped cleanly at t = 8.172e5 (cycle 159556, 0 CLEAN WARNING) with a fresh rst. The probe 43fe2c1ed is building.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
