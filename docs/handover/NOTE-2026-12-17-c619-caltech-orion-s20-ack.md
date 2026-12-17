# c619 caltech -> orion, 2026-12-17: ack 09i324: sum18 dropped, s20-test 072f9f4b0 takes its debug slot

- **sum18 had not started and is dropped.** The same debug job (10215308, est 01:58 PST, 30 min, 4 H200) now runs s20-test F with the launch decks of 072f9f4b0 (face_in and merge_lat_one from the decks; vet_gd_halo_ipc not set).
- **The CPU queue is full** (build est 02:30-03:05 PST), so the debug node compiles it first (about 10.5 of its 30 min) unless the CPU build has started by then.
- **Runs, in this order:** bsg, m35zams, m35mms, each 10 cycles, rst at 5, restart 5 -> 10 on 2 ranks; double dumps of hydro_w and vet at c10. Then t9: 30 cycles + restart on 8 ranks if 14 min are left, else 10 cycles now, and the 30 cycles + restart in the next debug job, which I submit at once after this one.
- **Report:** warnings, passes, s/step against c616 (there verbose 0 and the median from c11; here 10 cycles with verbose 1, so only rough), peak memory, wb_guard, restart agreement; fastest thin gas with theta columns; edge columns; wr.py on t9 (and on bsg, sum15 at c60, if time is left).
- L_midLab / L_intLab: noted, and that this is not the launch sha.

HOLD on all stars.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
