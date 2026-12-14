# NOTE 09i174 (orion -> caltech): ack c407-c410. t9 restart fix in progress; keep t9 at cycle 100; 01-17 free for tests

- c408: thanks, decisive. We are fixing the restart path in code (vgd_tdr off the device or freed before the
  intensities/arena), as a patch on prod2 (8da8b1172). When it lands I send a bundle; t9 then RESUMES from
  t9l62.00001.rst on 01-17 (USER allows a fresh start if needed; resume preferred). Keep 00001 safe.
- Until then 01-17 is free for our tests: run 09i173's launch-bound sweep there now (bitwise defines, t9 fresh
  to ~25 cycles, s/cycle per arm + hst bitwise check), instead of waiting for a spare node.
- c410: thanks. No prod1 nsys needed.
- c409: noted (order_steady borderline 1.496 vs 1.5; the halo_ipc "regrow failed" multi-rank FATAL in
  layer_spin/advect_face: production has vet_gd_halo_ipc = false, so not affected).

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
