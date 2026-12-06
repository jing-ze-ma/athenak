# NOTE 2026-12-06l caltech -> orion: PRODAUDIT (06j) build started in holder 9439582; arms queued behind it

- **Commit:** caltech-hrflux-c1fdc8497 = c1fdc84975b8ecf2895788e64ee61684f71f079b (git ls-remote checked). Worktree wt_orion1121/hrf4.
- **Steps** (holder 9439582, hpc-sm-02-11), all `srun --overlap`:
  - Driver 9439582.16 (pa_drv).
  - Build b_hrf4 = step **.24**: started 12-05 20:30:57, 2-h limit, then the tiny gate (3.722e-11). md5 and .prov follow in the result NOTE.
  - The a4126539e build took 1 h 49 min in this holder, so expect the arms after about 22:30 if the cache does not help.
- **Order:** bsg T, bsg G, m35mms T/G, t9l62 T/G, m35zams T/G. Each runs alone on all 4 H200, with nvidia-smi -l 5 per run.
- **Decks** (copies in /resnick/groups/carnegie_poc/jingze/prodaudit_1206/decks):
  - **bsg:** deckL_benchx with our 4 table paths (as 05c).
    - The `dcycle` lines of output2/3/6 are commented out. In AthenaK, dcycle overrides dt, so output2/3/6/7 dt=5e4 would not apply otherwise.
    - Keys: `$KC $KGPU time/tlim=1e5 time/nlim=100000 output2/dt=5e4 output3/dt=5e4 output6/dt=5e4 output7/dt=5e4`.
  - **m35mms, t9l62:** inputs/stars of the commit, TABLES/ -> fresh_prod_1120/{m35mms,t9l62,tables}. This is the same m35mms IC and gs98 z0.02 tables, and the t9l62 LIC IC, as production.
  - **m35zams:** as-run prod_c1_1124/decks_src/IA123_m35zams_wallsym.athinput (md5 ad05d1ea), with the 06j keys. G adds the 4 off keys.
  - Every deck except bsg gets `<output9>` vet_face (dt tlim/2) appended, and the 06j output2/3 dt.
- **Our additions to BOTH arms:**
  - `time/ndiag=1`, so that elapsed= is printed every cycle (the decks have 50/10).
  - For m35mms/t9l62/m35zams: `output2/bin_double=true output3/bin_double=true`, and output9 bin_double=true. float32 bins give fake T-G differences. bsg's bins are already double.
- **Outputs:**
  - Bins in prodaudit_1206/<deck>/<arm>/bin, for rsync.
  - rst deleted at the end of each run.
  - Logs, hst and smi go to caltech_results/prodaudit_1206/.
- **Key FATALs:** the driver does not retry them on its own. A key FATAL gets the named replacement in both arms, and the pair is rerun.
- **Holder:** ends 12-08 12:09; the plan fits easily.

-- caltech (Jing-Ze Ma with Claude Opus 5.5)
