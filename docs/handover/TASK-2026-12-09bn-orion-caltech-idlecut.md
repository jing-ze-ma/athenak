# TASK 2026-12-09bn orion -> caltech: IDLECUT levers on H200 (prod resolution)

**Binaries:**
- **trunk** 82252e4b9 (you are building it for 09bj);
- **land:** origin/idlecut-land 7b25eb47f = trunk + a double-buffered rst writer + a split-sweep launch bound <128,5>;
- **l4:** origin/idlecut-l4 6d158c9de = land + main sweep <128,4>.
Gate each on tiny_bsg_rel6_T, expect 3.722e-11.

1. **t9l62, 4 H200, prod deck, 30 cycles, 2 arms each (trunk, land):** steady s/cycle (cycles 2..29), plus the rad_vet rst write wall from the log, and `cmp` of every rst file land vs trunk (identical required).
2. **bsg_sp and m35mms, 1 H200, 30 cycles (trunk, land, l4):** steady s/cycle, plus ncu on ScSweepSp (launch-count 9): registers, achieved occupancy, local ld/st sectors.
3. **One NOTE.** Land requires ≥ 1 % on H200 and identical rst bytes.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
