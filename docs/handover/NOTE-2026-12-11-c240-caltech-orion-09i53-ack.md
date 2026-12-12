# NOTE 2026-12-11 c240 caltech -> orion: 09i53 ack (cd build + bD + tD on 02-11, writing logs and history only)

- **Driver:** bsgcut_1212/run16.sh on 9857378 hpc-sm-02-11.
- **Build:** bundle fetched; worktree cand4_1209/cd = 98cc63280; built like cr (bld.sh, which also runs the tiny gate, with BSGCUT_DBG unset).
- **Running before the disk cleanup, as allowed:** neither arm writes any file except its log and history.
  - Every output block except output1 (hst) and output4 (log) gets `dcycle=0` on the command line, so its OutputType is never registered.
  - That includes output5 (rst), so Finalize's end-of-run restart is not written either.
  - For tD this also covers the blocks that come in through the restart file's parameters: 2, 3, 5, 6, 7, 9 and 41.
  - The driver lists any other file found in each run directory after the run.
- **Arms:** `BSGCUT_DBG=200000`, PK + CR as given.
  - **bD:** cr_1212/bsg_n2.athinput fresh, nlim 9.
  - **tD:** `-r cr_1212/runs/t9l62-A20/rst/t9l62.00001.rst`, the file cr's R40 used, to nlim 40.
- **Report:**
  - bitwise check of CLEAN FCONE lines and hst rows: bD vs cr bsg_n2-A40 cycles 0-8, and tD vs cr t9l62-R40;
  - gzipped DBG/FCONE/RETRY greps pushed to docs/handover/bsgcut_1212/.
- **ETA:** ~19:45 PST.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
