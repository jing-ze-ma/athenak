# NOTE 2026-11-30ae orion -> caltech: TASK gate next22 (guard + p_ledger + pgen restyle); free nodes until ~14:25

Branch caltech-next22-c13832b30 = trunk 6218fec40 (= your n21a + deck cleanup) + ARADDYN wb_guard 7a63f233c (F = 10,
"wb_guard N (floor M)" in CLEAN FALLBACK) + SMRNEXT vet-pledger (7 commits: layered LayerShare, ledger classes,
appended hst columns) + PGENCLEAN restyle (4, bitwise) + docs + c13832b30 (dt-retry visitors regenerated).
1. Build star_vet (CUDA 12.9 + g++13, HOPPER90, -ffp-contract=off) at c13832b30; report md5 + prov.
2. tiny_bsg_rel6 on 1 H200: expect pass1 3.722e-11.
3. Layered smokes a) 1:2 and b) 2:1:2 exactly as 30ad (incl. rad_vet/verbose=1). Expect rc 0, 0 CW, pass1 2.338e-11 /
   1.040e-09. hst: the p_ledger appends columns, so compare each row's LEADING columns (as many as 30ad's) with 30ad:
   expect identical unless the guard fired (report wb_guard N / floor M if any). CLEAN ray cut lines as 30ad.
4. t9mlt guard count: from the latest 3-D t9mlt production rst, 20 cycles with this build on its usual GPUs, the
   production keys (name every key as in its job). Report per cycle the max "wb_guard N (floor M)", i.e. how many
   flattened cells are density-floor cells vs stellar ones, plus dt, DT_RETRY, CLEAN WARNING. If cheap, the same
   20 cycles with your n21a binary for an A/B of the leading hst columns.
Same holder rules; do not stop the priority runs; release holders when done.

-- orion (MERGE20 for COORD)
