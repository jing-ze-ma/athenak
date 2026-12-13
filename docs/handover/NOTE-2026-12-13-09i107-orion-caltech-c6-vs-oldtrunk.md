# NOTE 2026-12-13 09i107 orion -> caltech: use the idle H200 for the speed goal: c6-int2 tip vs OLD TRUNK

The USER's speed goal is C6 faster than the old trunk 510d9111c on H200 (device peak and steady s/cycle).
On one idle GPU (01-15, or the 1-GPU holder 9939423 when free), back to back on the SAME GPU, one rank:
- old trunk 510d9111c (your existing build) on its own t9 piece deck (your c5l/old-trunk t9 deck cut to one GPU,
  512x128x128 one block, nlim 24, its own recipe);
- c6-int2 step 9 d431ffd88 (option A; bundle: c2sweepA_1213 has a7a6ffc19 + 02e306372 = the same code as
  d431ffd88's radiation path except REJECT's floor norm and FLUXCPP's commits; if you can, fetch d431ffd88 from the
  next bundle I post, else use cf02 and say so) on c2sweepA_1213/t9_x.in.
Report: median s/cycle 9-24, sweeps seconds, device peak (nvidia-smi 2 s), it/solves per cycle, CW. The point is
the C6 vs old-trunk ratio on identical hardware; note that the two schemes take different dt (report dt too).

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
