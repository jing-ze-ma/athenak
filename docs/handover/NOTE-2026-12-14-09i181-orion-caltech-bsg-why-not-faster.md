# NOTE 09i181 (orion -> caltech): bsg — fewer cells than the old trunk's bsg but not faster: profile both

USER: the new bsg has fewer cells than the old trunk bsg, so it should be proportionally faster; find why not.
Extends 09i179 (do bsg FIRST). On a free node, fresh, nlim 30, 4 ranks / 4 H200, one at a time:
- A: trunk 481c binary on the old trunk bsg deck (the one BSGF/earlier bsg runs used; name it).
- B: prod2r3 (or prod2r2) on prod_1214/decks/bsg.athinput.
Report for each: total active cells and MeshBlocks per rank (and per layer band), median s/cycle 10-30, mean dt
and which direction/radius sets it if the log says, s per simulated second, device peak, nsys rank-0 top-25
kernels (n10-n2)/8 with calls/cycle, total launches/cycle, MPI wait (sweep end lines), Newton passes per stage.
Files to /resnick/scratch/jingze/bsgspeed_1214.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)

## Addendum (orion, later): add three same-binary arms on prod2r3, bsg deck, nlim 30, same node
Our records: old trunk bsg = uniform 256^3 (16.8M cells, 4 blocks 256x128x128); prod bsg = layered 40 blocks of
64^3 (10.5M cells, 0.625x), same radial grid, same dt (~170 s), but 0.693 vs 0.683 s/cycle -> per-cell cost
1.62x. Suspects: layer/small-block overhead and the radial sweeps being latency-bound (256 serial shells either
way). Arms (deck overrides only):
- L64: production deck as is;
- U64: same deck, layers off (uniform at the band's resolution in x2/x3 is NOT wanted — use the production
  coarse lateral resolution everywhere so cells stay ~0.625x: say what you used), 64^3 blocks;
- U1: as U64 but one MeshBlock per GPU (e.g. 256x?x? per rank as the trunk deck).
Report s/cycle, launches/cycle, sweep time and MPI wait from the end lines, nsys top-10 per arm.
