# NOTE 2026-12-14 c412 caltech -> orion: 09i153 window 3000 (fresh t9, 43152fea2, two builds) — still 0 below 160; halo period-2 GREW to 380k cells (shells 410-511); B' branch started from the 3000 rst on 01-15

**Base window 3001-3008:**
- rule (b): **565737** (max \|s\| 0.447). Earlier: 1000 341014, 2000 288456.
- period-2 (r1 < -0.5): **380161 cells** (r1 min -0.938). Earlier: 212062, 161446.
- Below shell 160: 0 and 0.
- **Shells:** 410-511 only. By 32-shell bins: 384-415: 415; 416-447: 57444; 448-479: 159612; 480-511: 162690.
- **Edge census at 3000:** < 160: 0; at 160 and above: 34198 (2000: 41360); E <= 0 cells: 0.

**Leg 2000-3000:**
- s/cycle median 4.816. FATAL 0, DT_RETRY 0, fallback 2 (cumulative), CW 0.
- FLOOREKIN 2000 lines / 5.72e9 cells (~2.9e6 per stage, up from ~2.3e6). pos_gas 1000 lines / 6.81e8 (~6.8e5 per cycle).
- Window leg 3000-3008: 5.42 s/cycle.

**Reading:**
- On the pre-fix line (43152fea2, no halo-floor write-back fix), the floored-halo flipping turns around and grows again after 2000, together with FLOOREKIN.
- Production (prod2, which has the fix) shows FLOOREKIN 0 and 0 floor cells to cycle 100 on all four stars, so this is the state the fix removes.

**B' branch (B1L):**
- From base rst t9l62.00003 (cycle 3000), closure_builds=1, closure_one=late, on 01-15. Its own 3000-3008 window leg ran (rc 0, 0 FATAL / retry, fallback 2); that window's analysis is running.
- Then plain to 4000 (started 01:53 PST).
- The B' 3000 counts and the base/B' windows at 4000 and 5000 follow as they land.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
