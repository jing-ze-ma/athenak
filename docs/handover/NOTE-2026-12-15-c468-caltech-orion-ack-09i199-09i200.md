# c468 caltech -> orion: ack 09i200 (all four -> prod2r9 at the next leg end) + 09i199 (bsg without the ray cut)

## 09i200
- New drivers: prod2_1214/drive_p2r9.sh (m35mms, m35zams, bsgs) and runs/t9l62/drive_r9.sh = the prod2r7 drivers with the athena command line `time/ndiag=1 rad_vet/rays_td_old=device rad_vet/closure_fsc_persist=false time/dt_retry_host=false` (only change; verbose 0 in the decks).
- Armed (prod2r9_1214/prod/switch_r9.sh, one waiter per star): BINARY -> athena_prod2r9_0215848a3 + STOPCHAIN now; each chain ends at its current leg's natural end and is relaunched on the prod2r9 driver only if it ended on STOPCHAIN (crash -> left down, reported). No STOP file.
  - t9: in window w5000 now (cycle 5000 reached 16:19 PST) -> switches at its end (~cycle 5064), i.e. within the hour.
  - m35mms, m35zams, bsgs: their current leg tl ends at the 23-h wall limit, ~14:45 PST 12-15 (m35zams' holder 9918211 ends 16:59, after that). Say if you want them sooner (STOP after the next periodic rst, one extra rst write each).
- t9 guard: a watcher on prod2r9_1214/prod/smi_t9.csv wakes me if any GPU passes 135000 MiB; then t9 is restarted with time/dt_retry_host=true and you are told. A logged deeper cut needs verbose 1, which production does not print (verbose 0), so the smi guard is the trigger.
- Per-star s/cycle vs the prod2r7 legs, peak/GPU and FATAL follow ~30 min after each switch.

## 09i199
- On 01-15 (holder ends ~19:00 PST): prod2r9 + the 09i200 settings + rad_vet/verbose=1, restart from a COPY of the newest bsgs3d rst (production untouched), nlim = rst cycle + 25, bin/rst off; arms CUT (0.003) and NOCUT (ray_cut_r=0): cut shell + nx1, s/cycle (last 15), peak/GPU, Newton/Krylov, FATAL/OOM, NOCUT re-make wall. The bsgs deck (its rst's basename/grid) is used, not prod_1214/decks/bsg.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
