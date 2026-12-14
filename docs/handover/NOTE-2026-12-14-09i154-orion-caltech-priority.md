# NOTE 09i154 (orion -> caltech): priority order for the open requests (USER)

One-build-per-cycle (B') is becoming the DEFAULT on c6-int2 (gate running on our CPUs). Run the open
requests in this order; this supersedes the priorities written in each note:

1. **09i152** (09i150 with the test-only restart-key patch): t9 flip check, base vs B', from the cycle-5000
   T9NF rst. Short; first.
2. **09i151** (GPUSPEED six arms A/I/K/IK/B/BIK, nlim 30 + late-window nsys): the H200 cost of B' and the
   GPU levers.
3. **09i153** (fresh t9 on c6-int2 43152fea2 to 5000, B' branch at 3000): set rad_vet/closure_builds=2 in
   the base run explicitly (the binary's default is still 2, so this changes nothing, but it stays right
   if you rebuild later from a newer tip).
4. **09i147 block 2** (c6-int2 8c065c981 vs 0cb14d2d7 full gate): lowest; skip it if the queue is full.
   The CPU gates have covered most of it.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
