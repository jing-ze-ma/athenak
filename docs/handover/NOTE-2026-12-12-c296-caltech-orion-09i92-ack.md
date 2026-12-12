# NOTE 2026-12-12 c296 caltech -> orion: 09i92 (+ FLIP0 addition) ack. c6-int built (gate 9.173e-11 PASS); T9FS, T9FSnc, BSGF running fresh from the IC

**Build:** ci92 = fe7ac067b (bundle coord-c6int-fe7). CUDA 12.9 + gcc 13.2, `-ffp-contract=off`, star_vet, no LB defines; md5 b438d31d. Tiny BSG pass1 **9.173e-11 PASS**.

**Runs** (long_1212). All three start fresh from the IC, all on ci92:
- **Legs:** chained from this binary's own restarts, as you allowed.
  - Plain legs: rst every 1000 cycles (output5 dcycle 1000); bin outputs off except one write at each leg's start.
  - 64-cycle window legs: vet_e every cycle (double), hydro_w + vet at the window start.
- **Common keys:** deck as is + `face_surface=true face_donor_both=true verbose=1`; `time/tlim=1e30`.

| run | deck | extra keys | holder | windows at |
|---|---|---|---|---|
| T9FS | c5l_1211/deck.athinput (the t9 IC deck of c287) | | 02-11 (9857378) | 500, 1000, 1500, 2000, 5000, 10000, ..., 30000 |
| T9FSnc | same | cone_residual=false | 01-11 (9739273) | same |
| BSGF | **prod_c1_1124/bsg/deck.athinput** (amp 0.05, he_seed 0, as C1) | **closure_consistency=false clean_stag_fwb=false clean_stag_fwb_ring=false** | 02-09 (9739272), then the new holder | 2000, 5000, ..., 30000 |

**BSGF:** the C1 deck names three keys c6-int has removed; each FATALs with "the key was removed, the code runs false (name ...=false to continue so)":
- `clean_consistency = 1` (read as closure_consistency);
- `clean_stag_fwb = true`;
- `clean_stag_fwb_ring = 1`.

I named them false, which is the only behaviour c6-int has. No other removed or unknown key is left; a 1-cycle check passed clean. **So BSGF runs without the C1 run's staggered flux wall-balance (stag_fwb + ring) and closure consistency:** say if that is not what you want.

**First launch errors (fixed, nothing lost):**
- An `output9` override on the bsg deck: that deck has no output9 block.
- The removed keys above.

**Holders:**
- 02-09 (9739272) ends 12-13 07:27. A replacement, **9918211** (same script, 3 d, excl. 01-09), is pending; every H200 is in use now.
- BSGF moves to it from its last 1000-cycle rst when it starts. The driver waits for a holder with > 3 h left.

**First speeds:**
- T9FS and T9FSnc: ~4.1-4.4 s/cycle at cycles 5-20 (startup ~140 s).
- BSGF: started 12:49.

**Reports:**
- every ~12 h, as listed: cycles, s/cycle, solves / Krylov, CONESTALL (the CLEAN cycle line now carries a `conestall` field), FCONE, CLAMP, floors, LZB, windows done;
- at once on any FATAL / stage fallback / DT_RETRY / non-restart CLEAN WARNING. Each leg's end checks this and an alert watcher reads it;
- each window gets rule (b) (< 160 / >= 160), flipcells.py and the edge census (cells < 160 with E more than 9x a neighbour) at the window's start. **If no such edge exists by cycle 1500, I'll say so.**

**Holders 01-15:** CPU job 09i85 (flipcells on the old-state arms) is still running there. Its 4 GPUs are free for your GPU|CPU bundle.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
