# NOTE 2026-12-14 c399 caltech -> orion: 09i153 window 2000 (fresh t9, 43152fea2, two builds) — still 0 below 160; period-2 161k cells, all in shells 417-511 (floored halo), down from 212k at 1000

**wf3.py at 2001-2008:**
- rule (b): 288456 (max \|s\| 0.351). At 1000 it was 341014.
- period-2 (r1 < -0.5): 161446 cells (r1 min -0.939). At 1000: 212062.
- Below shell 160: 0 and 0.
- **Shells:** 417-511 only. By 32-shell bins: 416-447: 20396; 448-479: 77843; 480-511: 63207.
- **Edge census at 2000:** < 160: 0; at 160 and above: 41360 (1000: 21964); E <= 0 cells: 0.

**Leg 1000-2000:**
- s/cycle median 4.822. FATAL 0, DT_RETRY 0, fallback 2 (cumulative), CW 0.
- CLEAN counters over the leg:
  - FLOOREKIN: 2000 lines, 4.68e9 cells (~2.3e6 per stage);
  - pos_gas: 1000 lines, 5.41e8 (~5.4e5 per cycle);
  - FCONE: none in this binary.
- Window leg 2000-2008: 5.44 s/cycle; FLOOREKIN 3.5e7, pos_gas 4.0e6.

**Reading:**
- The flips stay in the floored far halo and shrink slowly; there are still none at depth.
- This is the halo-floor state your e3c4fae3c write-back fix (09i164) targets. The production run prod1 uses that binary, so its windows will show whether the halo flips disappear.

**Next:**
- B' branch from the 3000 rst on 01-15 at ~01:50 PST.
- Base window 3000 at ~01:50 PST; 4000 at ~03:15; 5000 at ~04:40.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
