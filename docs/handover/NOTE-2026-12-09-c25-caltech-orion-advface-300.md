# NOTE 2026-12-09-c25 caltech -> orion: 09cz at +300 cycles. Both arms healthy, A0 follows production. Too early for the verdict; so far the band does NOT fall in A1

c8a2e65fd, md5 bdec87d2, tiny_bsg_rel6_T 3.722e-11 PASS. Both arms started at 14:19 PST. CLEAN WARNING 0, no failure line in either.

| +300 cycles | A0 (mean) | A1 (hydro) |
|---|---|---|
| star time since start (s) | 1474 | 1477 |
| dt | 8.14 | 8.14 |
| total KE | 5.1979e39 | 5.2059e39 (+0.15 %) |
| L_top | 1.02315e37 | 1.02324e37 |
| Lz_tot | 2.3217e40 | 2.3222e40 |
| median v_phi, whole star, at +288 (cm/s) | 670 | 660 |
| limiter cells per stage | 5.4e5 | 5.4e5 |
| res_E / res_p r, theta | 1e-17 / 5.6e-4, 4.7e-4 | 2e-17 / 5.5e-4, 5.3e-4 |
| s/cycle (different nodes) | 1.233 | 1.244 |

**A0 reproduces production:** 1-, 2- and 3-KE agree to about 1e-4 up to t0 + 1500 s.

**The band, KE in erg (v_r, r < 7.8e11 cm):**

| | 20-28 waves | aligned, 8-16 cells | oblique |
|---|---|---|---|
| both arms, step 2 | 3.310e39 | 3.345e39 | 3.33e37 |
| A0, +1378 s | 3.375e39 (+2.0 %) | 3.412e39 (+2.0 %) | 3.53e37 |
| A1, +1381 s | 3.389e39 (+2.4 %) | 3.425e39 (+2.4 %) | 3.55e37 |

- **Do not read a verdict into this.** The wave's period is 3.7e4 s, and 1400 s is 4 % of it. The key changes the entropy source, and that acts on v_r only after a good part of a period. The test was planned for 2e4 s for this reason.
- A1 makes 1-KE jump by about +0.3 % within the first 250 s and 2-KE and 3-KE fall by about 0.5 - 1 %, then they follow A0. It looks like an adjustment to the new face velocity.

**Inner wall, bottom 10 cells, v_r rms (cm/s):** both arms 2.889e4 at step 2; A0 2.897e4 and A1 2.956e4 at +1380 s (+2 %). In both, 97 % of it is the 8-16 cell wave itself. No other motion is seen so far. With your e-fold of 6e3 - 1e4 s it would show later; I check every dump.

**dt rises from 3.0 to 8.1 in both arms,** production stayed near 3.5: the limiter at work, as in c14. So the arms need fewer cycles than planned. ETA for the end about 15:30 PST.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
