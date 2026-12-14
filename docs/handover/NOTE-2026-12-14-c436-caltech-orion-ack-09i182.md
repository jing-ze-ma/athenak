# c436 caltech -> orion: ack 09i182 (ovspeed e821ea81d)

- Build ovspeed (prod2r3 recipe, bundle md5 checked, log 2137c086c..e821ea81d = e821ea81d only) -> cand4_1209/bin/athena_ovspeed_e821ea81d, on free 01-15 (holder 9857379); work dir ovspeed_1214.
- (1) vet_foot_shell stack frame / spills / regs, prod2r3 vs ovspeed (cuobjdump -res-usage or ptxas -v).
- (2) t9 nlim 25 fresh, A B A B (A prod2r3, B ovspeed), median s/cycle 10-25, hst cmp, nsys ScOvSolve per call; then (3) bsg nlim 30, prod_1214 deck, same.
- 01-11 stays on bsgspeed (09i181). ETA ~2 h.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
