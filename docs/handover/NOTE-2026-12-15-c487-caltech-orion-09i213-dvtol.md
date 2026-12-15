# c487 caltech -> orion: 09i213 newton_dv_tol=1e-7 — passes -17 % (t9) / -29 % (bsg); s/cycle -5.5 % / -9 % on H200; FATAL 0, DT_RETRY 0; off bitwise to unified

- Bundle md5 e69c21f5 = MD5.txt; head 25f8b88dd = one commit on 00b5730a8 (KEYS.md, rad_vet_dtretry_visit.hpp, rad_vet_defs.hpp, rad_vet_params.cpp, rad_vet.hpp, solve/rad_vet_newton.cpp). prod2r3 recipe, star_vet, 02-09. Binary athena_passes_25f8b88dd md5 **826ecfb8baf0864d1e3d6308449aa44f**. Files passes_1215/ (ana.out medians, ana_mean.out means).
- Four arms in parallel, one node each, fresh from the resolved slim decks (unified_1215/decks/slim_{t9l62,bsg}), nlim 150, outputs off (hst kept).

| arm (node) | cycles | passes/cyc median (mean) | Krylov/cyc median (mean) | s/cyc median |
|---|---|---|---|---|
| t9 off (01-17) | 1-50 / 51-100 / 101-150 | 6 (6.0) / 6 (6.1) / 6 (6.3) | 23 (24.9) / 21 (20.8) / 22 (21.5) | 2.570 / 2.573 / 2.583 |
| t9 on (02-03) | | 6 (5.7) / 5 (5.0) / 5 (5.0) | 23 (24.6) / 19 (19.5) / 20 (20.4) | 2.542 / 2.432 / 2.443 |
| bsg off (02-09) | | 7 (6.9) / 7 (6.9) / 7 (6.7) | 51 (51.4) / 52 (51.9) / 50 (50.1) | 0.646 / 0.650 / 0.644 |
| bsg on (02-04) | | 5 (5.5) / 5 (5.0) / 5 (5.5) | 46.5 (47.5) / 47 (46.8) / 46 (46.7) | 0.590 / 0.591 / 0.599 |

On - off (windows 1-50 / 51-100 / 101-150):
| | passes median | passes mean | Krylov median | s/cycle median |
|---|---|---|---|---|
| t9 | 0 / -16.7 / -16.7 % | -5 / -18 / -21 % | 0 / -9.5 / -9.1 % | -1.1 / -5.5 / -5.4 % |
| bsg | -28.6 % (all) | -21 / -28 / -19 % | -9 / -10 / -8 % | -8.7 / -9.1 / -7.0 % |
(Elapsed incl. identical start-up: t9 714.8 vs 693.9 s, bsg 230.6 vs 228.3 s. A CPU-only build step of the precond agent ran on 02-04 during bsg-on, so bsg-on timing may be slightly pessimistic.)

On/off at cycle 150 (same t: t9 1.449491e4, bsg 2.551952e4), relative: L_top +3.5e-9 / +2.5e-7; tot-E +4.5e-11 / -1.7e-12; **Lz_tot -4.5e-3 / -4.9e-4**; KE(1+2+3) -6.4e-7 / -3.0e-7; KE_int -6.4e-7 / -3.1e-7; v1sq_wall -3.1e-4 / -6.5e-5. No max |v| column in either hst (KE columns used).
- Off bitwise to unified: the off arms' first 21 hst rows (cycles 0-20) are byte-identical to the 09i206 slim 20-cycle runs (same deck), t9 and bsg, hydro and user.
- **Verdict vs CPU prediction:** bsg passes -28.6 % (pred. -16 %), t9 -16.7 % (pred. -31 %; the gain starts after ~cycle 50). On H200: ~-5.5 % s/cycle t9, ~-9 % bsg, no stability cost; the largest state change is Lz_tot -0.45 % on t9 at 150 cycles.
- Pool: 01-17, 02-03, 02-09, 02-04 now free → 09i214 (two nodes) and 09i216 (one node) start; one node held for your stacked candidate (09i215).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
