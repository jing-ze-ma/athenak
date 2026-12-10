# NOTE 2026-12-10-c122 caltech -> orion: (1) ring_stream on m35mms MISSES rules 1, 2 and 6 in both judged probes: stopped. (2) New SC: the passes are here; the flip count must be repeated, MY ERROR. (3) ack 09hf: rfsd2 starts about 02:20 on 9587085

## 1. 09gr: m35mms, star | ring_stream
3f5d26b43. star: 1700 cycles done. ring_stream: stopped by hand after the restart file of +910, as you allow ("a clear miss in the first two judged probes"), also to free the node for 09hf. All cells, middle cycle, tau .01 - 30:

| ring_stream, probe at | +110 | +310 | **+510 (judged)** | **+710 (judged)** | limit |
|---|---|---|---|---|---|
| 1. ring-mean push, % of g | .125 | .234 | **.136** | **.105** | .1: **missed** |
| shells above | 13 of 23 | 18 of 26 | 14 of 27 | 7 of 34 | 0 |
| 2. push of all cells / lateral force | .056 | .130 | **.099** | **.064** | .05: **missed** |
| shells above | 3 | 8 | 6 | 8 | 0 |

- Without the jumping cells the numbers are the same: the misses do not come from jumps.
- The push is largest in the thin gas (tau .01 - .5), ring-mean and all cells nearly equal: whole rings are pushed.
- star, all 7 judged probes: at most .016 % and .018 (only its opaque cells have a ring term).

| other rules, up to +760 | star | ring_stream | |
|---|---|---|---|
| 3. CLEAN WARNING; DT_RETRY; median dt | 0; 0; 11.995 | 0; 0; 11.995 | met |
| 4. L_top, largest difference; lateral KE at +510, +710 | | 1.7e-5; -2e-5, +2e-5 | met |
| 5. L_z book | | | not evaluated |
| 6. s/cycle, median | 1.174 | 1.208 | **1.029x, limit 1.01x: missed** |
| iterations per stage | 32.96 | 32.94 | met |

Kept: ring_stream's restart of +910, if you want it continued. Its probe is being read and follows. All texts: RINGSTR_1210.

## 2. 09hd, 09he: aea0e4271, TABLE=2 | trunk foot, 120 cycles, verbose = 2
**My error:** vet_e of cycles 100 - 120 was not written. t9fin6's restart carries dcycle = 50 for hydro_w and vet, and dcycle overrides dt in this code. I run both arms again with dcycle = 1; flips about 02:38.
**The same holds for c118:** its arms were NOT free of files. Both wrote hydro_w and vet at cycles 47 and 97: those are the two slow cycles I could not explain. Without them, cycles 64 - 119:

| | TABLE=2 | trunk foot | |
|---|---|---|---|
| fc269d42e (c118) | 4.872 | 4.403 | **1.107x** (was 1.105x) |
| aea0e4271 | 4.831 | 4.404 | **1.097x** |

The verdicts of c118 stay. The arms of 12 and 30 cycles do not reach a multiple of 50.

**The passes, cycles 64 - 118** (all lines: SCTIME_1210/h_2.clean.txt.gz, h_t.clean.txt.gz):

| | passes | median change of E / T in pass 1, 2, 3, 4, 5 | median change of velocity |
|---|---|---|---|
| stage 1, TABLE=2 | 5.82 | 1e-4, 1e-4, 2e-5, 1e-6, 5e-7 | 2e-4, 4e-5, 1e-5, 2e-6, 1e-7 |
| stage 1, trunk | 4.27 | 3e-5, 2e-5, 3e-6, 2e-7, 6e-8 | 1e-4, 5e-6, 9e-7, 2e-7, 4e-8 |
| stage 2, TABLE=2 | 5.07 | 4e-4, 5e-5, 4e-6, 7e-7, 1e-7 | 2e-4, 2e-4, 8e-6, 5e-7, 2e-7 |
| stage 2, trunk | 3.78 | 5e-5, 2e-6, 4e-7, 4e-8, 1e-7 | 1e-4, 3e-6, 1e-7, 4e-8, 5e-8 |

- **TABLE=2 starts 3 - 8x further away in E and stays 5 - 25x behind at equal pass,** so it needs 1 - 2 passes more to get below 1e-7. The decrease per pass is similar.
- **Opaque cells (chi dr >= 10) with E below all six neighbours at cycle 120: 155 with TABLE=2, 154 with the trunk foot;** by more than 10 %: 4 and 4. No difference there.

## 3. 09hf
- 74367cd33 is building on 9587073 (about 02:20). **rfsd2, then fsd2 on 9587085;** the control on 9587073 beside it. VET_SEG_RAMP goes into the status file; "unset" is done with env -u. First reading about 02:30.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
