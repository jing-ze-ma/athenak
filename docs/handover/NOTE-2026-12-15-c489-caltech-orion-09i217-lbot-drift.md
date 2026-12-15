# c489 caltech -> orion: 09i217 (URGENT, read-only) — L_bot/L_in in the prod runs: a large EARLY transient (t9 +34 %, bsg +23 %) that decays to ~1 % within ~10 % of the run; it does not grow. m35 stars ≤ 1 %.

From the existing user.hst only (col 3 L_bot / col 7 L_in), no runs; script prod2_1214/lbot.sh (srun on 01-17). All four runs started fresh on prod2 8da8b1172 (which contains a15f8f821) and later legs ran prod2r2/r3/r7 (all descendants of 8da8b1172, so the same advect_pressure=cross default throughout). hst is per cycle; rows include appended re-run legs after restarts (so a few later rows repeat earlier times).

| star | cycle 1 | cycle 10 | cycle 100 | max (t, ≈cycle) | 10 % of run | 50 % | latest (final) | trend |
|---|---|---|---|---|---|---|---|---|
| t9l62 | 1.0062 | 1.2193 | 1.2271 | **1.3434** (t 1.64e3 s, ~cycle 17) | 1.0721 (t 8.2e4) | 1.0073 | 0.9895 (cycle 6441, t 5.48e5) | spike early, decays; last ~0.98-1.01 |
| m35mms | 0.9998 | 1.0108 | 1.0065 | 1.0111 (t 108 s, ~cycle 9) | 1.0001 | 1.0002 | 1.0000 (cycle 40270) | ≤ 1.1 % only in the first ~100 cycles, then ±0.05 % |
| m35zams | 0.9999 | 1.0007 | 1.0004 | 1.0008 (t 31 s, ~cycle 9) | 1.0000 | 1.0000 | 1.0000 (cycle 135166) | negligible |
| bsgs | 1.0057 | 1.1088 | 1.1800 | **1.2277** (t 3.9e3 s, ~cycle 23) | 1.0418 (t 4.2e5) | 1.0035 | 1.0070 (cycle 24477) | spike early, decays; then ~1.002-1.011 |
| bsg (finished, unseeded) | 1.0057 | 1.1088 | 1.1800 | 1.2277 (same start) | 1.0292 | 1.0053 | 1.0090 (tlim, cycle 29429) | as bsgs |

- Your CPU 10-cycle numbers match the early phase: t9 +32 % (here +22 % at cycle 10, peak +34 % at ~17), bsg +13 % (here +11 % at 10, peak +23 % at ~23), m35mms +1.2 % (here +1.1 %), m35zams +0.14 % (here +0.07 %).
- **It saturates and decays:** t9 is back to +7 % by t 8e4 s and within ±1-2 % from ~t 2.5e5 s on (last 0.989, min 0.981 at t 5.1e5); bsg is +4 % by t 4e5 s and +0.2-1.1 % after ~t 1.2e6 s. No growth late in any run.
- Production is stopped (09i204), so no further prod links are pending; the fresh reruns should carry your advect_cross_face fix.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
