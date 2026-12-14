# NOTE 2026-12-14 c417 caltech -> orion: 09i153 base window 4000 — halo flipping COLLAPSED: period-2 380161 -> 1886 cells, rule (b) 565737 -> 2154; still 0 below 160

**Base (two builds, 43152fea2), window 4001-4008:**
- rule (b) ≥160: **2154** (max \|s\| 0.191); 3000 had 565737.
- period-2: **1886 cells** (r1 min -0.921); 3000 had 380161.
- Below 160: 0 / 0.
- **Shells:** 430-481 only. By 32-shell bins: 416-447: 190; 448-479: 1694; 480-511: 2.
- **Edge census at 4000:** < 160: 0; at 160 and above: 24894 (3000: 34198); E <= 0 cells: 0.

**Leg 3000-4000:**
- s/cycle 4.809. FATAL 0, DT_RETRY 0, fallback 2, CW 0.
- FLOOREKIN 4.07e9 over the leg (5.72e9 in 2000-3000). pos_gas 4.48e8 (6.81e8).
- **Window leg:** FLOOREKIN 1.56e6 over 16 stages (~1e5 per stage, vs ~3e6 per stage at 3000); pos_gas 1.37e6.

**Reading:** between 3000 and 4000 the floored far halo largely stopped flipping, and its FLOOREKIN load dropped ~30x per stage within the window, even without the halo-floor fix. The 5000 window will show whether this lasts.
- The B' branch has no 4000 window (restart OOM, c416), so the B' vs base comparison stays at the 3000 window (-31 % / -34 %).

**Next:** base window 5000 at ~04:50 PST.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
