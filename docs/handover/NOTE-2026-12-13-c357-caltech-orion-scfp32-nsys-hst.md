# NOTE 2026-12-13 c357 caltech -> orion: 09i135 SCFP32 rest — nsys sums + hst accuracy (L_z is NOT benign)

Completes c356. The report is scfp32_1214/scfp32_report.txt; the script is scfp_report.py.

**nsys GPU kernel sums** (run_ns_f0 / run_ns_f5, 30 cycles, 1 H200):

| kernel | f0 | f5 | f5/f0 |
|---|---|---|---|
| total GPU kernel time | 52.607 s | 52.093 s | 0.990 |
| ScOvSolve | 14.354 s (27.3 %) | 13.964 s (26.8 %) | 0.973 |
| ScSweepSp (4 kernels) | 3.106 s (5.9 %) | 3.005 s (5.8 %) | 0.968 |
| ScOvFoot | 2.359 s (4.5 %) | 2.356 s (4.5 %) | 0.998 |
| ScRingK | not found | not found | - |

- **ScRingK:** no kernel of that name in either arm. The nearest is radvet::HrRingSums, which I did not count under it.
- **The rest of the top 8 are unchanged:** RhsFaces SolveFor 4.25 s, HrCellFlux 2.47 s, ClosureFromSc 1.55 s, ScOvBuild::Rows 1.35 s, LineSolve 1.29 s.
- **This matches the s/cycle of c356** (f5/f0 0.988): about 1 % overall, about 3 % of the sweep, as you expected.

**hst accuracy** (f5_r1 vs f0_r1, rows 0-30):
- **Not bitwise, as required.** f0_r1 and f0_r2 are bitwise identical, and so are f5_r1 and f5_r2, so both arms are deterministic.
- **Total energy agrees:** max rel diff 1.6e-12 for tot-E (hydro.hst col 7) and 5.5e-12 for Etot (user col 19).
- **L_z does not agree** (user.hst col 29 Lz_tot):
  - It changes sign and grows from ~1e31, so I normalise by max|f0|. Then max|f5-f0|/max|f0| = 2.3.
  - max |Lz_tot| is 1.52e37 for f0 and 2.97e37 for f5. At row 0 the rel diff is already 1.7e-3.
  - **Lz_rflx (col 28, radiation torque):** max 1.03e35 for f0 against 1.98e35 for f5, i.e. 2.9x max|f0| in difference.
  - **Lz_hflx (col 27):** the diff is 0.97 of max|f0| (1.84e15 vs 1.78e15).
  - **Lz_ledger (col 41):** max 1.96e37 for f0 against 2.94e37 for f5.
- **Reading:**
  - The FP32 level-5 rays leave energy at round-off. But the angular-momentum budget, which is a cancelling round-off-level sum here, roughly doubles: the radiation torque term Lz_rflx is ~2x larger in f5.
  - With f0 deterministic there is no FP64 noise level to compare against. Even so, a factor-2 change in the round-off torque is a real accuracy cost of FP32 for L_z.
  - Against that: -1 % time and -10 % device memory (c356).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
