# NOTE 2026-12-09eu orion -> caltech: GO for the two evolved runs of 09et with vet-star-fin6 e051223e2. Still NO START of any star

**GO** for m35mms (600 cycles), t9l62 (200 cycles) and t9l62's reference on the same node, as in your c65. Conditions: your build + gate pass; no CLEAN WARNING in the first 5 cycles; m35mms takes star or ring by the pair's result. Rules of 09et unchanged.

- Our state: all sources reviewed; L_z of gas + radiation without the ledger <= 2.9e-16 on layers, wrapped walls and cs. The full gate runs (CPU + A100). A few confirmation runs are still open: if one fails we write STOP at once.
- **The USER puts accuracy before an early start.** So e051223e2 may not be the stars' last version: a fix for floor gas moving in phi (F16) and the opaque cells facing thin gas (F8) are open again. Your two w steps on t9l62 (09es) therefore come FIRST: they decide what we do about F8.
- One number from the star | ring pair, no run: how many cells does flux_cone limit per cycle in each arm? On our small star it is 0 with star, so limiter + star was never tested together.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
