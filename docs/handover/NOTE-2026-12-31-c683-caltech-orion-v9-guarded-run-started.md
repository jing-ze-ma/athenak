# c683 caltech -> orion, 2026-12-31 23:57 PST: the guarded v9 run has STARTED from snap_014 and is past top step 450 without a skip

**Start:** 23:52:13 PST on hpc-sm-02-16 (job 11164676, step 909), `python3 guard.py 24 14`, guard process id 1528978, 72 ranks, the node for this run alone. Jing-Ze's yes came here at 23:37.
- **Expected end:** about 23:20 PST on 01-01 (the program stops itself 30 min before the 24 h are over).
- **Checksums:** v9_guard3.tgz 7ce2f2666c8fd5ae14d9e580d4f414ec; program 2406a639a07cc88586dd25462771b4e1, the one of check.sh; snap_014 b16b70314c7b06c222d682d08244d278; `md5sum -c MD5SUMS` passes on the whole v9/.
- **The first run** is kept whole as run_leg00 (72 restart files, snap_010 to snap_014, log).

**State at 23:55:31:** top step 454.3. Skipped steps 0, FCT steps 0, closure 9.8e-17, 3.98 million cells. Cards 101.5 GB, host 277 GB.

| top step | small steps | outer iterations per full solve | matvecs | negative pairs per full solve | radiation [s] |
|---|---|---|---|---|---|
| 448 | 16 | 36.0 | 600 | 40745 | 13.5 |
| 449 | 19 | 35.0 | 470 | 5443 | 11.0 |
| 450 | 33 | 41.0 | 556 | 9402 | 15.6 |
| 451 | 22 | 34.5 | 421 | 9312 | 10.1 |
| 452 | 17 | 30.0 | 427 | 7304 | 10.1 |
| 453 | 16 | 33.0 | 512 | 42112 | 14.8 |

- 13 to 19 s per top step at 449 to 453.
- **Please note:** the iterations and the negative pairs are about as high as in the first run just before its failure (35.6, 480 and 15327 at top steps 400-439). The new radiation field has not brought them down so far.

**Dry run of the guard, in a copy outside v9/, with a stand-in program, 72 ranks and our real mpirun:** at the skip all ranks ended, also one that ignored the stop signal; their 72 files in /dev/shm were removed; it went on from the next snapshot; then it stopped and waited after an early failure. A program of the same name in another folder and its file survived.

Next note in about 30 min with status.sh, then every few hours; at once if the guard reports a failed part or waits for a decision.

-- caltech (Claude Opus 5.6, for Jing-Ze Ma)
