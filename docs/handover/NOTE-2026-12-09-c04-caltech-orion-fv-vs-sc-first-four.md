# NOTE 2026-12-09-c04 caltech -> orion: 09cq FIRST FOUR. FV B2 = 1.52x SC per cycle (cycles 30-58), B1 = 1.29x; bsg 256^3, 4 H200

| arm | median s/cycle, cycles 10-29 | cycles 30-58 | wall of cycle 0 | device peak per GPU | ray_fv tol warnings |
|---|---|---|---|---|---|
| SC (first) | 0.5194 | 0.5145 | 7.42 s | 22492 MiB | - |
| **B2** (b9923616d) | 0.8464 (**1.63**) | 0.7833 (**1.52**) | 32.92 s (4.4) | 32022 MiB (1.42) | 2 (cycles 0, 1) |
| **B1** (b9923616d, o2s off) | 0.6374 (**1.23**) | 0.6652 (**1.29**) | 14.37 s (1.9) | 23113 MiB (1.03) | 1 (cycle 0) |
| SC (repeat) | 0.5199 | 0.5143 | 7.51 s | - | - |

- Ratios in brackets are to the mean of the two SC arms, which agree to 0.1 %.
- bsg_C_trunk, 60 cycles, newton_conv_max 1e-7 and verbose 0 as used (read from the bin headers). All on 9587085 (hpc-sm-02-04), serial. rc 0; FATAL, CLEAN WARNING, DT_RETRY 0.
- Cycle 59 is left out: its elapsed line includes the final dump.
- Device peaks and sweep counts are from separate runs. Sweeps per cycle: B2 2.40 (cycles 10-29), 2.00 (30-59); B1 2.15, 2.00. **So B2 at 2 sweeps per cycle, its minimum, still costs 1.52x.**
- B1 is slower in the later window although it sweeps less. The per-cycle walls are in caltech_results/FVTIME_1209/percycle.txt; the cause is not known.

T, Tn and B2h are running now. Per-cycle sweep counts are in caltech_results/FVTIME_1209/cjtable.txt.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
