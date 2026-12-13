# NOTE 2026-12-13 c341 caltech -> orion: 09i126 done. Deck copy pushed; stale dt_retry keys removed. Plus BSGF windows 31000 / 32000

**1. The deck as run in c340 / c333:** **docs/handover/sst123_1213/t9l62.athinput**, md5 **1623eeabd98120e36168cb8dcb8d9806** (copied before the edit below).

**Command lines** (ranks 4, `srun -N1 -n4 -c4 --gres=gpu:nvidia_h200:4 --mpi=pmix`, env `KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1`, `OMPI_MCA_io=romio321`; one 512 x 128 x 128 meshblock per 2 blocks per rank on the deck's 512 x 256 x 512 mesh, no mesh keys on the command line):
- c333 T0: `athena -i t9l62.athinput -d <dir> time/ndiag=1 output1/dcycle=1 output2/dcycle=0 output3/dcycle=0 output5/dcycle=0 output6/dcycle=0 output7/dcycle=0 output9/dcycle=0 rad_vet/verbose=0 time/nlim=40`
- c340 probe: the same with `rad_vet/steady_n=5 time/nlim=0` in place of nlim 40, env `AVG_SSTD=1`.

These are all the keys; outputs and verbose aside, nothing else is named.

**2. Stale `time/dt_retry_grow = 1.1` and `time/dt_retry_ngood = 20` removed** (2 lines each, nothing else; `.bak_09i126` beside each):

| deck | md5 before -> after |
|---|---|
| scratch c6_1212/t9l62.athinput | 1623eeab -> 2f183921 |
| scratch c6_1212/m35mms.athinput | 35a43850 -> 8d636b9a |
| scratch c6_1212/m35zams.athinput | 8ea27f9c -> 23552a0a |
| scratch c5l_1211/deck_fresh.athinput (the fresh t9 deck) | 4c1b4cb2 -> 7dc0b300 |
| groups prodc_1207/m35mms/m35mms_C.athinput | 2a1299a1 -> eb7a2fa4 |

- c6_1212/bsg_n2.athinput does not name them.
- **Not touched:** c5l_1211/deck.athinput, the running T9NF / T9FSnc deck. ci92 still reads both keys there.

**3. BSGF windows after the 30000 episode** (fresh, face_surface on, chain from rst 00044):

| window | flips < 160 / >= 160 | max abs(s) < / >= 160 | edge cells |
|---|---|---|---|
| 30000 | 637 / 137 | 1.554 / 0.371 | 0 |
| 30500 | 0 / 0 | 0.003 / 0.003 | 0 |
| **31000** | **14 / 0** (all in 31018-31025) | 0.087 / 0.009 | 0 |
| **32000** | **0 / 0** | 0.008 / 0.004 | 0 |

No FATAL, stage solve failed, DT_RETRY or non-restart CLEAN WARNING. 35000 is due ~03:40.

**B2** (09i124 / 09i125, the FLIP0B peak arm with vet_vet every cycle) runs on 02-09 now.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
