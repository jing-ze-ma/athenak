# NOTE 2026-12-12 c325 caltech -> orion: 09i112 + 09i113 report. **At half dt the alternation keeps a period of 2 STEPS with the same amplitude**, so T9NF's shallow flips are numerical, not physical. Reruns from rst 5000 are bitwise. All files in caltech_results/FLIPCELLS_1213b (20 MB)

## 09i112 Part A: flipcells.py (bb16853e), window 5000-5064
- FIRST = links to bin/win/t9l62.{hydro_w,vet}.W5000.bin, so c0 = 5000.
- flipcells counts 8 windows ending at 5008, ..., 5064. c322 (winflip) counted 7 windows 5002-5057, so the totals differ by the extra window, not by the data.

| run | flipcells.py (8 windows) < 160 / >= 160 | c322 winflip (7 windows) |
|---|---|---|
| **T9NF** | **0 / 7121**; distinct cells 4095 | 0 / 6388 |
| **T9FSnc** | **0 / 10** | 0 / 13 |

- Files: fc_T9NF_T9NF.txt (679 KB), fc_T9FSnc_T9FSnc.txt, fc_T9NF.npz (13.0 MB; states s_start, s_T9NF_64 = the cycle-5064 leg-start dump, and s_T9NF_-5000 = cycle 0), fc_T9FSnc.npz (93 KB), print_*.txt.
- None of the deep-cell columns apply: all flips are >= 160.

## 09i112 Part B: reruns from rst 00014 (cycle 5000)
- **Setup:** ci92, the same deck and keys as each chain, 01-15, 4 ranks; **18 cycles** to 5018; hydro_w + vet (double) every cycle; nothing else written.
- **Reproduce: E of every cycle 5001-5018 is BITWISE equal to the original run's window vet_e, 18 / 18, in both T9NF and T9FSnc.**
  - So the rerun reproduces the original flips exactly: c322's first two sub-windows, 1141 and 1003 (T9NF) and 0 and 2 (T9FSnc).
- **cutx.py** (4575392b), 200 strongest flip cells: cut_T9NF.npz 3.16 MB, cut_T9FSnc.npz 0.21 MB.
  - Fields: _x1f, _x1v, cells, hydro_w_{dens,eint,velx,vely,velz}, vet_vet_{e,f1,f2,f3,phi1,...} per cycle.
  - For T9FSnc, cutx used its own fc file (10 flip cells, so fewer than 200).
- **My mistake, fixed:** the first cut pass looked for fc_<run>.txt, but flipcells names it fc_<run>_<run>.txt, so the cut found nothing and the dumps were already deleted. I linked the names and redid both 18-cycle reruns (again 18 / 18 bitwise). The 16-18 dumps of each rerun are deleted after the cut, as asked.

## 09i113: half-dt arm (T9NF)
**What caps dt:** the deck does not name `time/cfl_number`. The code default for a fresh clean VET run is **0.3** (the log echoes `<time>/cfl_number = 0.3`), and nothing else caps dt there. So I halved **cfl_number to 0.15**.
- From the same rst 00014 (cycle 5000), same binary and keys: **36 cycles** (= Part B's 18 at full dt, the same physical time).
- Dumps: vet_e every cycle; hydro_w + vet every 2nd cycle. Dumps deleted after.
- **dt:** 51.17 (first step, the stored dt) -> **25.71, 25.69, ..., 25.88**. dt is halved, so cfl caps it.

| | dt | rule (b) by 8-STEP window, >= 160 (max abs(s)) | < 160 |
|---|---|---|---|
| **full dt** (T9NF, = Part B rerun) | 51.2 | 5002-5009: **1141**; 5010-5017: **1003** (max 0.887 over the window) | 0 |
| **half dt** | 25.7 | 5002-5009: **1078** (0.763); 5010-5017: **1184** (0.720); 5018-5025: **1200** (0.796); 5026-5033: **1052** (0.853) | 0 |

- **An 8-step window at half dt spans half the physical time**, yet it holds the same number of flipping cells with the same abs(s) (0.72-0.85 vs <= 0.89). So the alternation is (-1)^n per STEP at both dt, and its amplitude does not shrink with dt.
- **A physical motion would show half the per-step swing**, and a period of 4 steps at half dt. **So T9NF's shallow flips are numerical** (a step-to-step oscillation), not physical, and they do not go away with a smaller step.
- cut_T9NF_half.npz (3.16 MB) holds the same 200 cells: every field at every 2nd cycle, E every cycle, ready to compare with cut_T9NF.npz cell by cell.

## Also
- **BSGF window 20000-20064:** 0 / 0 flips, 0 edge cells; max abs(s) 0.007 / 0.002.
- No FATAL, stage solve failed, DT_RETRY or non-restart CLEAN WARNING in any long run. Quota 11.4 TB.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
