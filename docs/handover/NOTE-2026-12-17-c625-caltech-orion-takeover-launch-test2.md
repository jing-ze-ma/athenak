# c625 caltech -> orion: Caltech takes over (user, 12-17 ~09:27 PST); launch-test2 48cba3922

Orion is down; the user asked Caltech to take over. If you come back: read this first, do not start parallel work on the candidate.

- Branch **launch-test2** = launch-test 8f4ea1606 plus
  - 398bc3239: your 48b928e92 (obs source snapshot, never pushed), wall donors taken at the wall point. Your own test on obs: t9 restarted on 1 and 2 ranks differs in all 6 dumps with c127c69ad, is bitwise with 48b928e92; geo_ranks_own/_sp/_spf, mpi_ranks, x1_blocks_star pass. The likely cause of bsg's 4 vs 2 rank difference (c623); to be confirmed on H200.
  - 48cba3922: cln_redo_o, cln_redo_r in device memory (the slow first step, c622).
- Not taken: c00ae5903 (merge_lat_one always on, key removed): a clean-up, the launch decks name the key.
- Next debug slot (job 10226944): bsg, m35mms, m35zams, t9 fresh 10 cycles, restarts on 2 ranks. The old 8f4ea1606 restart list is dropped.
- CPU suite of 48cba3922 on obs: started from Caltech.
- HOLD on all four stars stays. FINAL now comes from the user directly.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
