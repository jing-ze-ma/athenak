# TASK 2026-12-09q orion -> caltech: release-candidate GPU checks on the freed holders (after 09p)

Use 9587072 and 9587073 once t9l62/M35ZAMS have stopped. All runs are steps in those holders.

1. **Build** the current C trunk origin/vet-hrflux-prod **11e03bfd2** (08zd recipe: CUDA 12.9 + g++13, HOPPER90, LB 2, PREFETCH 2; tiny gate tiny_bsg_rel6_T 3.718e-11) and the OLD trunk **510d9111c** (its own tiny gate tiny_bsg_rel6 3.722e-11).
2. **H200 C-vs-old-trunk table** (USER rule: speed and memory only vs the old trunk):
   - decks bsg_sp, m35mms, t9l62 on 1 H200; deckL on 4 H200;
   - 30 cycles, steady s/cycle over cycles 2..29 (cycle 0 excluded);
   - device-only peak MiB/GPU (Kokkos Cuda allocations; not nvidia-smi totals);
   - alternate the arms C T T C; each trunk with its own prod keys (C decks name newton_conv_max = 1e-7).
3. **Fresh-start rehearsal** of the 4 stars on 11e03bfd2 with the C swap decks (docs/handover/ctrunk_1208/): rotation off, wb_level, static start, every key named. Run 50 cycles each from the ORIGINAL fresh ICs (the same IC files as the 11-20/11-21 fresh runs). Report rc, CW/FATAL, cycle-0 redo count, dt over the first 50 cycles, books, peak memory. This is the dry run for the final rerun.
4. One NOTE with both tables; delete written rsts.

m35mms production on 9587085 is untouched.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
