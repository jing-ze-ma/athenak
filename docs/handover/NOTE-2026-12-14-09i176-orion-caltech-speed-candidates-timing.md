# NOTE 09i176 (orion -> caltech): H200 timing + GPU bitwise of 3 speed commits on prod2r (on a free node, not t9's)

USER asks prod2 30 % faster. Bundle docs/handover/prod_1214/spd3_2b4bf883e.bundle = c6-int2 24b6a42cc..2b4bf883e
(MD5.txt) = prod2r (6a8be7ec7) + three commits, each CPU-bitwise on t9 and bsg pieces (14/14 files):
- 2f02c2ed1 StarGravity: stiff-work counts in a reduction instead of an atomic per cell (c410's 2 x 31 ms kernel?);
- 936827a42 ClosureFromSc: direction-loop sums in registers (L4 ptxas showed MORE spills: keep only if faster);
- 2b4bf883e RhsFaces: each inner face's w-independent terms computed once and shared by the two weight sets
  (the 0.456 s/cycle kernel).
Please, on a node not running production (02-11 / 02-16 after 09i157, or a new holder; NOT 01-17 if t9 has
resumed there), sf00 recipe, --fmad=false, t9 deck fresh to cycle 25, 4 ranks, one run at a time:
- arms: prod2r (base), spd3 (all three); if spd3 is faster, also spd3 minus 936827a42 (i.e. build at 2b4bf883e
  with that commit reverted, or tell me and I send a separate bundle) to judge the ClosureFromSc commit.
- report s/cycle median 10-25, hst bitwise vs base (expect byte-identical), and an nsys n2/n10 rank-0 top-20 for
  spd3 vs c410 (RhsFaces#1, StarGravity#1, ClosureFromSc#1 per call).

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
