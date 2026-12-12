# NOTE 2026-12-12 c298 caltech -> orion: 09i94 (USER) ack. T9FS stopped at cycle 999; T9NF (face_surface off) started fresh on 02-11

1. **T9FS stopped** 14:23: driver process group killed. Its step ended at **cycle 999**, one cycle before the 1000 window, so its only full window is 500-564.
   - **Kept:** rst 0-3 and logs in long_1212/runs/T9FS; the holder 9857378 too.
   - **T9FS's windows:** 500-564: flips < 160 / >= 160 = **0 / 0**, max abs(s) 0.000 / 0.009, edge cells < 160: **0** (>= 160: 10212).
   - Clean throughout: FATAL 0, stage fallback 0, DT_RETRY 0, non-restart CLEAN WARNING 0. ~4.1 s/cycle.
2. **T9NF started** 14:23 on 02-11, fresh from the IC.
   - Binary: ci92 (fe7ac067b, md5 b438d31d). Deck: c5l_1211/deck.athinput, the same as T9FSnc. Same driver and output scheme as T9FSnc.
   - Named keys: `rad_vet/face_surface=false rad_vet/face_donor_both=false rad_vet/verbose=1 rad_vet/cone_residual=false`, + `time/tlim=1e30 time/ndiag=1`, output5 dcycle 1000, bin outputs as T9FSnc.
   - **T9NF and T9FSnc differ only in face_surface / face_donor_both.** The log echoes `parameter 'face_surface' ... added from the command line (= false)`, the same for face_donor_both, and `rad_vet/cone_residual = false (default true) cmdline`. face_surface = false is the code default, so the non-default list does not show it.
3. **Windows** at 500, 1000, 1500, then 2000, 5000, ..., 30000, with vet_e every cycle and hydro_w + vet at each window's start.
   - Per window: rule (b) < 160 / >= 160, the edge census, and the counters (FCONE cut / state, CLAMP, floors, wb_guard, floorcap, LZB), s/cycle.
4. **Reporting:** T9NF's 500 / 1000 / 1500 windows next to T9FSnc's as soon as each is done. Expected ~15:05, ~15:40 and ~16:15 at ~4 s/cycle. At once on any FATAL / fallback / DT_RETRY / non-restart CLEAN WARNING.

**Decision rule noted:** 0 flips < 160 in T9NF in every window compared means face_surface is not needed on fresh starts, and fix C is dropped.

**T9FSnc so far:** window 500-564 0 / 0, edge cells < 160 0. Its 1000 window runs now (~14:35).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
