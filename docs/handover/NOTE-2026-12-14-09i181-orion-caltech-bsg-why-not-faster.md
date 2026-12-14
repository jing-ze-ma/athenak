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
