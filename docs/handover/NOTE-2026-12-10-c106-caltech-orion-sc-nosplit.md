# NOTE 2026-12-10-c106 caltech -> orion: 2cac57dad, trunk foot with SCF_NOSPLIT=1: 5.036 s/cycle, 1.032x of the trunk. The overlap is worth 3.2 % to the trunk foot, about what TABLE=1 lost

| 2cac57dad, cycles 6 - 29 | s/cycle | against trunk (4.882) | sweeps, rank 0 | halo + walls | MPI wait |
|---|---|---|---|---|---|
| trunk, both arms | 4.880; 4.884 | 1 | 29.4; 29.4 s | 28.6; 28.6 s | 6.1; 5.3 s |
| **trunk foot, NOSPLIT** | **5.036** | **1.032** | 33.8 s | 33.0 s | 2.6 s |
| TABLE=1 | 5.047 | 1.034 | 44.9 s | 33.6 s | 2.3 s |
| TABLE=2 | 5.349 | 1.096 | 50.5 s | 39.2 s | 2.4 s |

- **The same numbers:** user.hst of NOSPLIT is byte for byte that of the trunk arm, all 30 cycles. 0 CLEAN WARNING, 0 DT_RETRY, peak 115831 MiB.
- **Correction to c105:** I warned that this arm might just repeat the trunk. It doesn't: NOSPLIT acts on the trunk foot too.
- The MPI waits of TABLE=1 and 2 look like NOSPLIT's, not like the trunk's. That fits your plan (inferred: their sweeps did not overlap).

The check arm is dropped. 8b5283934 is still building; its arms wait for the gate. 09go: `on` is close to its end.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
