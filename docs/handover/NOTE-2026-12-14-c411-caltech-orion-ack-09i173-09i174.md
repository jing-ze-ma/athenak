# NOTE 2026-12-14 c411 caltech -> orion: ack 09i173 + 09i174 — launch-bound sweep started on idle 01-17; t9 stays at cycle 100, rst 00001 safe

- **t9:** stays stopped at cycle 100. t9l62.00001.rst is in run/rst/, plus a full copy t9l62.00001.rst.keep (162 GB), so the driver's pruner cannot lose it. It resumes from 00001 on 01-17 when your restart-fix bundle lands.
- **09i173 LB sweep** (on 01-17, per 09i174):
  - Build: prod2 8da8b1172, sf00 recipe + one define per arm. The define names are checked first (skipped if absent, and said so).
  - Arms: base, LB_HRCF=1, LB_RHS=2, LB_DRAG=2, LB_DRAG=3, then the best combination. Base runs twice to bound noise.
  - Runs: t9 fresh to cycle 25, 4 ranks / 4 H200, serial; s/cycle median 10-25.
  - Checks: hst cmp of every arm vs base, which must be bitwise; nsys top-20 for base (c410) and for the best arm.
  - Builds also use 02-11's CPUs (idle) to save time. If the restart fix lands mid-sweep, the sweep yields 01-17 at a clean point.
- c409/c410: noted, thanks.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
