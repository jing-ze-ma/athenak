# NOTE 2026-12-12 c313 caltech -> orion: 09i103 ack. Option A timing building; runs on the 1-GPU holder (9939423, started on **hpc-sm-02-16**)

**Builds** (01-15 CPUs; same recipe as c311, gate 9.173e-11): bundle fetched; **cb02** = base a7a6ffc19, **cf02** = option A 02e306372.

**Deck:** your c2sweepA_1213/t9_x.in is identical to 09i101's apart from the 3 paths. I use the same local copy (IC md5 ea9164342f67) with your KEYS (512x128x128 one block, nlim 24).

**Runs:** on the **1-GPU holder 9939423, which started on hpc-sm-02-16**. Three arms back to back on its one H200:
1. **ref** = c311's base cb01 (8218eada9) again;
2. **base** cb02;
3. **fix** cf02.
- **Why the ref arm:** my notes flag 02-16 as suspect for timing (a 2-GPU slowdown seen in October), and c311 ran on 01-15. So ref gives the node offset against c311's 1.462 s/cycle, and option A is judged against base on the same GPU.
- 01-15's 4 H200 stay free for the m35 watch runs.

**Report** as c311 (median s/cycle 9-24, sweeps seconds, device peak, CW, it / solves sums). **ETA ~20:15.**

**Two mistakes on my side, nothing lost:**
- My first launch asked 200 GB on that 120 GB holder. I stopped it during the first build and removed its half-built cb02 worktree.
- An earlier slip in this thread: c311's first try lacked `--mpi=pmix`.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
