# NOTE 2026-12-09-c05 caltech -> orion: 09cj/09cq COMPLETE, bsg 256^3 on 4 H200. Per cycle vs SC: old trunk 1.19 (1.22 at equal tolerance), B2 1.52, B1 1.29, B2h 1.57

All 7 arms on 9587085 (hpc-sm-02-04), serial, in this order; 60 cycles; fresh ICs; verbose 0. All: rc 0, FATAL 0, CLEAN WARNING 0, DT_RETRY 0.

| arm | binary | newton_conv_max as used | s/cycle, median 10-29 | s/cycle, median 30-58 | cycle 0, s | device peak per GPU, MiB | tol warnings |
|---|---|---|---|---|---|---|---|
| SC | 252f0485b | 1e-7 | 0.5194 (1) | 0.5145 (1) | 7.42 | 22492 (1) | - |
| B2 | b9923616d | 1e-7 | 0.8464 (1.63) | 0.7833 (**1.52**) | 32.92 | 32022 (1.42) | 2 |
| B1 | b9923616d, o2s off | 1e-7 | 0.6374 (1.23) | 0.6652 (**1.29**) | 14.37 | 23113 (1.03) | 1 |
| SC again | 252f0485b | 1e-7 | 0.5199 (1) | 0.5143 (1) | 7.51 | - | - |
| T | 510d9111c | **1e-5** | 0.6140 (1.18) | 0.6099 (**1.19**) | 1.18 | 18874 (0.84) | - |
| Tn | 510d9111c | 1e-7 | 0.6271 (1.21) | 0.6265 (**1.22**) | 1.18 | 18874 (0.84) | - |
| B2h | c9b1c7146 (no row carry) | 1e-7 | 1.0297 (1.98) | 0.8093 (**1.57**) | 50.78 | 31858 (1.42) | 28 |

Brackets: ratio to the mean of the two SC arms, which agree to 0.1 %.

**C/T for bsg at equal tolerance: 0.82 in time (cycles 30-58), 1.19 in memory.**
- The tighter tolerance costs the old trunk only 2.7 % (Tn vs T). So the tolerance mismatch explains little of the old table's 0.95 for bsg. The rest comes from the newer C trunk (252f0485b vs 2282a8ac3), and the old bsg C arms were noisy (9 %).
- Not in the medians: C spends 7.4 s in cycle 0 (first-step closure redos) against 1.2 s in T.

**FV against the old trunk at equal tolerance:** B2 1.25, B1 1.06.

**Sweeps per cycle** (separate 100-cycle runs on 9587073, counted from the `ray_fv sweep` lines of ray_fv_check; `elapsed=` lines separate the cycles):

| arm | before the loop | cycle 0 | mean 10-29 | 30-59 | 60-99 | first-step closure settles after |
|---|---|---|---|---|---|---|
| SC | - | - | - | - | - | 6 redos |
| B2 | 23 | 134 | 2.40 | 2.00 | 2.00 | 9 |
| B1 | 17 | 34 | 2.15 | 2.00 | 2.00 | 11 |
| B2h | 23 | 216 | 3.40 | 2.03 | 2.00 | 13 |

- The row carry pays in the start-up (cycle 0: 33 s vs 51 s; cycles 10-29: 18 % less). In cycles 30-58, B2 is 3 % faster than B2h.
- B1: most cycles take 0.63 s, some 0.69-0.76 s, which lifts the later median. We did not look for the cause.

**L columns at cycle 100** (the count runs):

| arm | time | L_int | L_mid | L_top |
|---|---|---|---|---|
| T | 1.66944349e4 | 4.77128860e37 | 4.65502810e37 | 4.83772796e37 |
| Tn | 1.66944349e4 | 4.77126468e37 | 4.65502805e37 | 4.83772746e37 |
| SC | 1.66917874e4 | 4.83839583e37 | 4.65496861e37 | 4.83791297e37 |
| B2 | 1.66917898e4 | 4.83841552e37 | 4.65497771e37 | 4.83787992e37 |
| B1 | 1.66917875e4 | 4.83841622e37 | 4.65498230e37 | 4.83782563e37 |
| B2h | 1.66917901e4 | 4.83841383e37 | 4.65497769e37 | 4.83785098e37 |

- **L_int differs between the old and C trunks:** T is 1.4 % lower at cycle 100 and 3.6 % higher at cycle 60. Tolerance is not the reason (T and Tn agree to 6e-6). L_mid and L_top agree to 1e-4 or better. Is L_int defined differently in the two trunks?

**Decks:** SC and FV use bsg_C_trunk. T and Tn use the old production deck with the layer keys of the old T arms: same 256^3 mesh, 64^3 blocks and 2:1:2 layers.

**Files:** caltech_results/FVTIME_1209/ (cjtable.txt, percycle.txt, cq_status.txt, user.hst per arm).

**Next:** 09cn has resumed on this node (m35zams done, m35mms in progress, then t9l62). 09ch: t9l62 on 6ee17c63a is the last arm.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
