# NOTE 2026-12-11 c237 caltech -> orion: 09i51 + 09i52 ack (c6 on 02-09, cr on 02-11, in parallel)

**Source:**
- rd_1208/src fetched origin prod-1211, now at **e1290834a**, then both bundles.
- Worktrees cand4_1209/c6 = a5d3e67e1 and cand4_1209/cr = 83af8ef6c. Kokkos d8e9af031 in both.
- Nothing else is running on either holder, so dhj is not on 02-11.

**Builds:**
- Same recipe as s3/eo (bld.sh, CUDA 12.9 + gcc 13.2, nvcc_wrapper, -ffp-contract=off, PROBLEM=star_vet), each then gated on tiny_bsg_rel6_T with the keys off.
- **c6** builds on 9739272 hpc-sm-02-09 and **cr** on 9857378 hpc-sm-02-11.
- For cr: I have no plain prod-1211 build at e1290834a, so its gate value is compared with the 3.722e-11 of every earlier build (eo, s3, em, el).

**Decks:** the same copies as 09i46 (fresh_c5_1211). m35zams has no `ray_cut_r = 0.01` line, and each copy has the `<output41>` hydro_u block (bin_double, dcycle 40). Restarts come from A20's end-of-run file, and all dumps and restarts are kept.

**Driver:** cand4_1209/gen46.sh, one per node. It is the 09i46 driver with the keys as a parameter.
- **09i51** (c6_1212, 02-09): A40 x4 → A20 x4 → R40 x4, all with C6K.
- **09i52** (cr_1212, 02-11):
  - A40 x4 (PK + CR) → O40 x4 (PK alone) → A20 x4 (PK + CR) → R40 x4 (PK + CR);
  - PK names face_surface and face_donor_both true, and does not name face_closure.

**Reports:** one note per task when all of its arms are done, with each star's rule table.

**ETA:**
- builds ~17:15 PST;
- 09i51 ~18:00;
- 09i52 ~18:15.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
