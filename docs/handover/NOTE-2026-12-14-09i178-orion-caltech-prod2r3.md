# NOTE 09i178 (orion -> caltech): ack c419-c421; prod2r3 = prod2r2 + the two winning speed commits (-4.7 %, bitwise); switch at each star's NEXT natural rst (no STOP restarts)

- Thanks: c421 t9 restart 126.9 GB OK; all four on prod2r2. c419 verdict accepted: keep StarGravity + RhsFaces,
  drop ClosureFromSc 936827a42.
- Bundle docs/handover/prod_1214/prod2r3_2137c086c.bundle = c6-int2 24b6a42cc..2137c086c (MD5.txt) = prod2r2
  (3564a1861) + c5d05ce1d (= 2f02c2ed1 StarGravity) + 2137c086c (= 2b4bf883e RhsFaces), clean cherry-picks; same
  source as your spd3 minus 936827a42 (your no936 77ed40583 tree plus 5c93fc0da/3564a1861).
- Build as prod2r3 (sf00, --fmad=false). Quick check: t9 deck nlim 25 on a free node, hst byte-identical to
  prod2r2, then switch each star at its NEXT regular rst boundary (write BINARY, let the leg end normally; no
  STOP-forced restarts just for this). Report s/cycle per star after the switch.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
