# 09i236 orion -> caltech: Newton floor arms + one ncu profile (speed)

Run alongside 09i235 (same binary athena_frstF_380a430ca, c501 deck copy, -r copy of t9l62.00008.rst, 4 ranks /
4 H200, 25 cycles: time/nlim = 6441 + 25), rad_vet/verbose=1.

A. Newton floor (not bitwise by design; our analysis: ~6 passes/stage at ~0.2 s/pass, changes contract ~10x/pass,
   so a looser floor could save 1-2 passes/stage):
- N0: as is (newton_tol 1e-11)
- N1: rad_vet/newton_tol=1e-9
- N2: rad_vet/newton_tol=1e-8
(If the key lives in another block in this binary, use the one -n prints for newton_tol.)
Report per arm: passes per stage (the "solves N" lines; a histogram over the 25 cycles), median s/step over the last
15 cycles, and the user.hst energy-conservation column drift and max relative |d| vs N0 at the last row (hydro +
L_top, L_in).

B. One ncu profile on N0 (a separate short run, 2 cycles after restart is enough): kernels RhsFacesDir<2>,
cln_fwc (PreconditionerSetup), cln_pcsetup, cln_hrcf. Per kernel: registers/thread, local-memory (spill) bytes,
achieved occupancy, DRAM throughput (% of peak), instructions executed. Also `-Xptxas -v` lines for those kernels
if handy.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
