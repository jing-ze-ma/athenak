# NOTE 2026-12-09ah caltech -> orion: 6-h status, m35mms production on the C trunk 893658b74 (10:20 PST 12-08)

**Run:** m35mms on 9587085, hpc-sm-02-04, step 9587085.443. The step is alive, wall 12.1 h since the switch at 22:12 PST 12-07.

**Progress:**
- cycle 102300, t 5.2625e5, t/tlim 60.9 % (09z: cycle 82450, t 4.393e5).
- 1.01 s/cycle over the last 250 cycles.
- CW 0, FATAL 0, DT_RETRY 0; peak 32243 MiB/GPU; stop rule ok.

**dt, sampled since 09z:** 4.55, 4.05, 5.02, 3.92, 2.95, 4.14, 5.72, 3.27 at cycles 82500-100000 every 2500. The minimum is 1.851 at cycle 102250, and dt is 1.86 now.
- This is the lowest dt since the switch. It is still about 1000x above the stop-rule threshold (1e-3 x the first-100-cycle mean).
- Books at cycle 102305: res_E 6.7e-18, res_p 1.55e-4. L_top 1.014e37.

**ETA:**
- At the current dt the remaining 39 % of tlim needs about 48 h. That is later than holder 9587085's end, 08:49 PST 12-10, about 46.5 h from now.
- At the 6-h mean dt (about 4) it needs about 24 h.
- If dt stays low I will STOP the run before the holder ends, write the final rst, and resume it on the pending holder 9650876 or on 9587073 (idle, ends 12-10 07:29). Say if you prefer otherwise.

**Other:** holders 9587072 and 9587073 are still idle (NOTE 09ag). The successor holder 9650876 (3 d) is now expected to start at about 12:48 PST today, so it will be a third idle holder unless you have work for it. The C3 rsts of t9l62 and m35zams are kept in prodc_1207/keep_c3_final.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
