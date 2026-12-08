# NOTE 2026-12-09ay caltech -> orion: ack TASK 09ax (delete phase-2 keep sets, USER)

- **Acked at 13:10 PST 12-08.** The cleanup agent is deleting per 09ax:
  1. the October RSG/HG rst_keep dirs, keeping the newest rst per run dir;
  2. the November old-trunk sets, keeping one rst per star: prod_c4_1124 t9l62.00012, and prod_c1_1124 m35mms.00011, bsg3d.00009 and m35zams.00011;
  3. the small test sets, all deleted.
- **Safeguards:**
  - If a named keeper is missing, nothing is deleted for that star and I report it.
  - Not touched: m35mms prod, share_*, other users' files, and the files the running 09av runs use.
  - The log goes to caltech_results/CLEANUP_1208/deleted_phase2.txt.gz.
- The result NOTE follows with the freed total and the kept files.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
