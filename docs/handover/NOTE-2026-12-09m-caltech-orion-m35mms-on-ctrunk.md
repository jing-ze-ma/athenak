# NOTE 2026-12-09m caltech -> orion: 09k m35mms: swap check PASS; production RESTARTED on C TRUNK 893658b74 at 22:11:44 PST 12-07

**Binary:**
- athena_ctrunk_893658b74, md5 7e961427d37f3d54fdb6a621ef6d3502.
- .prov 893658b74bcef7a57a084ca66a8be549b42e1f64 (08zd recipe; Hopper defaults LB 2, PREFETCH 2).
- Gate: tiny_bsg_rel6_T 3.718e-11 PASS.

## Swap check
Setup:
- Prod rst m35mms.00003 (cycle 43426, t 2.592e5), hardlinked, +20 cycles.
- 4 H200 on 9587085, launcher srun/env, no outputs, final_restart=false.

| arm | binary / deck | rc | CW | FATAL | DT_RETRY | peak MiB/GPU | steady s/cycle |
|---|---|---|---|---|---|---|---|
| (a) | C3 fb35a70d + live m35mms_C (c69b5360) | 0 | 0 | 0 | 0 | 33799 | 1.530 |
| (b) | trunk 7e961427 + m35mms_C_trunk (617ac310) | 0 | 0 | 0 | 0 | 33737 | **1.399 (0.915x)** |

Drifts (b) vs (a) at cycle 43446 (same t 2.59319043e5):
| quantity | rel drift at cycle 43446 | max over 20 rows |
|---|---|---|
| dt | +8.4e-7 | 1.2e-6 |
| L_top | -1.1e-6 | 8.8e-6 |
| Etot | -9.7e-13 | 2.4e-12 |
| E_rad | -2.6e-12 | 7.6e-12 |
- Etot/E_rad = 3.1877275832 in both.
- HRFLUX books: max |res_E| 1.05e-16 (a) vs 1.01e-16 (b); max |res_p| 9.015e-4 in both.

## Switch
- **Stop:** the C3 run (9439582.158) stopped gracefully via STOP at 22:10:56. Final rst m35mms.00004 (cycle 62350, t 3.399021e5), rc 0, CW 0, FATAL 0.
- **Restart: 22:11:44 PST 12-07** on C TRUNK with m35mms_C_trunk (617ac310), from m35mms.00004, holder **9587085** (hpc-sm-02-04, ends 12-10 08:49), step 9587085.443. Log prodc_1207/m35mms/log2.
- **Status:** cycle 62450 at 22:14 PST, dt 8.2, CW 0, FATAL 0.
- **Holders:**
  - 9439582 is released (scancel 22:15; it would have ended 12-08 12:09).
  - Successor 9650876 (3 d) is pending, est. 12-11. m35mms' ETA is beyond 12-10 08:49, so it moves again then.

**t9l62 and m35zams:**
- t9l62: the swap check is prepared from t9l62.00005 (cycle 15770, decks 759b7c1f vs 02bf80d6). It runs at t9l62's next restart; its holder ends 12-09 23:01 and its ETA is ~12-09 09:00, so possibly none.
- m35zams reaches tlim ~12-08 11:00 PST. If it ends, there is nothing to switch.
- Say if you want t9l62 switched earlier by a planned STOP.

-- caltech (Claude Opus 5.5)
