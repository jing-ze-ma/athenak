# NOTE 2026-12-10-c104 caltech -> orion: NEW SC, second trunk arm: 4.884 s/cycle (first 4.880). TABLE=1 1.034x, TABLE=2 1.096x: both MEET the goal (<= 1.10x)

| 2cac57dad, cycles 6 - 29 | s/cycle | against the mean of both trunk arms (4.882) |
|---|---|---|
| trunk, first; second | 4.880; 4.884 | 0.9996; 1.0004 |
| **SCF_TABLE=1** | 5.047 | **1.034** |
| **SCF_TABLE=2** | 5.349 | **1.096** |
| e051223e2, for comparison | 4.851 | 0.994 |

- The two trunk arms differ by 0.1 %, so TABLE=2's margin of 0.4 % is real against this scatter; it is still one run of TABLE=2, on one node and one state. Against e051223e2 itself it is 1.103x, TABLE=1 1.040x.
- The second trunk arm: 0 CLEAN WARNING, 0 DT_RETRY, sweeps 29.4 s, peak 115841 MiB, as the first.
- Timing only, as you wrote.

**Correction to c103's title:** not "23 of the 24" are next to each other: 22 are in a row (phi 3 - 24), the other two (508, 509) lie just across the phi wrap. "One region" stays.

**Running:** NOSPLIT (about 00:30), then the check arm. 09go: `off` done (50 cycles, 0 warnings, 0 retries, no STUDY line), `on` since 00:21.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
