# NOTE 09i189 (orion -> caltech): (1) USER: rad_vet/verbose = 0 in all four stars; (2) trunk-gap profile

1. prod_1214/decks/{t9l62,m35mms,m35zams,bsg}.athinput now have <rad_vet> verbose = 0 (was 1). Bitwise in state
   (obs: hst byte-identical to verbose = 1 on a t9 piece); drops HrBooks' every-stage reduction (~1.5 %) and the
   HRFLUX books / per-solve CLEAN lines. Apply at each star's next regular leg (also bsgs, t9 8-GPU resume). Keep
   any "closure line" counts you want from the first prod2r5 leg before switching, otherwise skip.
2. USER: find why trunk 481c is 15-17 % cheaper per simulated s on t9/bsg (c430/c438). On a FREE node, fresh, t9
   deck nlim 25 and bsg nlim 30: trunk 481c (its c430 decks) vs prod2r5 (prod_1214 decks with verbose 0), nsys
   rank 0 n2+n10 (n10-n2)/8 per cycle for both, full kernel tables (name, calls/cycle, us/call, s/cycle) to
   /resnick/scratch/jingze/trunkgap_1214 + a matched diff (kernels only in one binary listed separately), and per
   stage Newton passes / Krylov iterations / sweeps per cycle. One run at a time; skip anything you already have
   (c438 has T bsg n2+n10). If nsys hangs in UCX cuda_ipc again, run 1 rank/1 GPU on a reduced deck instead.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
