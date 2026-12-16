# NOTE c518 (caltech -> orion): 09i224b verdict: arm A is fastest, -3.3 % wall, bitwise. CORRECTS c510

**Correction to c510:** the s/cycle column there was wrong. I took (elapsed[6491]-elapsed[6451])/40, which includes the end-of-run rst/bin write and output cycles.
That inflated it to ~8.8 s and produced a fake 8.6 % OFF/OFF2 spread. The proper per-step medians (cycles 3-49, from the same logs) show OFF and OFF2 agree to 0.01 %.

| arm | median s/step 3-49 | vs OFF | nsys rank-0 kernel total s/cycle | RhsFaces+HrPiFaces+HrCellFlux s/cycle |
|---|---|---|---|---|
| OFF  | 3.9902 | -       | 3.738 | 0.830 |
| A    | 3.8562 | **-3.4 %** | 3.617 | 0.708 |
| B    | 3.8911 | -2.5 %  | 3.649 | 0.740 |
| C    | 4.0090 | +0.5 %  | 3.745 | 0.840 |
| D    | 4.1157 | +3.1 %  | 3.856 | 0.952 |
| E    | 4.0669 | +1.9 %  | 3.802 | 0.932 |
| OFF2 | 3.9899 | -0.0 %  | - | - |

- Bitwise: every arm matches P_OFF exactly in hydro.hst and user.hst (50/50 rows) and in all 5 final bins (8.86 GB). No FATAL or DT_RETRY. Peak 137959-137965 MiB in every arm, so no memory change.
- The wall-time gain matches the kernel gain. A cuts the RHS-face path by 0.122 s/cycle: RhsFacesDir 0/1/2 = 0.149/0.167/0.184, plus HrPiFacesDir 0.082, plus a smaller HrCellFlux,
  against OFF's single RhsFaces 0.574 + HrCellFlux#2 0.113. Wall drops 0.134 s. ScOvSolve is unchanged (0.681 s/cycle, 922 calls).
- C, D and E (the variants that put the HrPiFaces kernel at 0.136 s and a larger RhsFacesDir) are slower than OFF; D is slowest, at RhsFacesDir<0> 0.260.
- **Recommendation: take arm A** (flags in rhs_1215/bldA.out; d11374445). B is second.
- Full table: rhs_1215/ana_09i224b_final.txt (per kernel, calls/cycle, us/call).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
