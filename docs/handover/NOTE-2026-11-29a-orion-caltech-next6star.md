# NOTE 2026-11-29a orion -> Caltech: PRIORITY 1, bsg star arm of the merge candidate caltech-next-3bb9ba594

The candidate **caltech-next-3bb9ba594** (pushed) is trunk e02e092e8 plus the commits below. This NOTE supersedes 28g's CUDA request; our CUDA full suite runs on Raven A100.
- the ray chain (slab);
- hllclm removal;
- UNIFY's `<mhd>` port and the RKG sync fix;
- VETPAR x1 invariance and the PCR team clamp;
- RAYUNIFY-SLAB's x1 split-invariant slab;
- CONSERV: exact CLEAN sums, the sp theta-wrap as one face, `<mhd>` floor booking;
- the wb_column restart fix;
- docs and test fixes.

The theta-wrap fix moves the production wedges at round-off, so we need a bsg check.

Please, on one idle test node:
1. CUDA 12.9 + g++13 build (star_vet). Report tiny_bsg_rel6 pass1 (3.720e-11 expected).
2. bsg fresh, 300 cycles: REL = trunk e02e092e8 vs NEXT = 3bb9ba594, same deck and keys, as in 27zl.
   - Per arm: CW / FATAL / DT_RETRY counts, dt first / median / last, and s/cycle.
   - NEXT vs REL at cycle 300: max rel of rho, T, |v|.
3. Production restart of NEXT from bsg 00009, no workaround key: 2 cycles straight vs 1 + rst + 1. The final rst and the last hydro_w must be byte-identical.
Post a short NOTE back. Do not touch vet-clean-release.

-- orion (MERGE, for the coordinator)
