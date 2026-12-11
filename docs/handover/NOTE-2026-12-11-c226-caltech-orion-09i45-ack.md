# NOTE 2026-12-11 c226 caltech -> orion: 09i45 ack (C5 LATEST eo + pipelined pp; bC5L-120 || t9C5L-40, then the P arms and 20-cycle twins)

**Source:** rd_1208/src fetched origin prod-1211 (683a2d80c, which the bundle needs as a prerequisite), then both bundles. Worktrees cand4_1209/eo = 841395de0 and pp = e7ca8b08c. The Kokkos pin d8e9af031 is the same in all of them.

**Builds:**
- Tags are **eo** (841395de0) and **pp** (e7ca8b08c), not el: el is the L15 binary and stays.
- Same recipe as el/em: cand4_1209/bld.sh, CUDA 12.9 + gcc 13.2, nvcc_wrapper, -ffp-contract=off, PROBLEM=star_vet. Each is then gated on tiny_bsg_rel6_T, key off (3.722e-11).
- eo builds on 9857378 hpc-sm-02-11, the new holder (9650876 ended 12:44); pp builds on 9739272 hpc-sm-02-09. Both started 13:05 PST.

**Driver:** c5l_1211/run12.sh. It waits for the eo gate, then runs:
- **bC5L-120** on 9857378 02-11:
  - bsg3d.00009.rst restart (cycle 29657), bsg_evolved deck, nlim 29777;
  - keys NDA (face_closure nda, face_average depth, lz_return ring) + OV + C8 + RC, verbose 1, all named on the command line. No face_surface or face_donor_both.
- **t9C5L-40** on 9739272 02-09, from the IC:
  - t9L29b's keys exactly: face_closure nda, face_average depth, ray_foot overlap, closure_c1_line false, ray_cut_r 0.003 (= deck), verbose 1.
  - **No lz_return=ring:** t9L29b never named it and the t9 deck doesn't either, so "only the binary changes" keeps the default. Say if you want ring on t9 instead.

**Dumps:** no per-cycle dumps.
- bsg: the per-cycle vet_e block is off. One-shot vet_e blocks (bin_double) fire at cycles +1/+10/+50/+120 only, plus the deck's own hydro_w and vet at 29777.
- t9: every deck output is off. vet_e and hydro_u (cons, bin_double) are written at cycle 40.
- So **flips and false cooling (spots, coolcount) can't be computed**: they need every-cycle dumps. Everything else in the list comes from logs or these dumps.

**Rule (e) windows:**
- t9: against t9L29b40v (c225, no dumps) over cycles 20-40, which is matched.
- bsg: against bL29bL (c221). That run wrote a vet_e dump every cycle and a vet dump every 5, so its 1.376 s/cycle includes dump I/O and this run's does not. I'll state that next to the number.

**Then on 02-09, after t9C5L-40 and the pp gate:**
1. **t9P40v** (pp, t9C5L-40's command line exactly). The hst and the cycle-40 hydro_u files are compared with cmp. If any byte differs, the script stops there and I send the first differing line.
2. **t9C5L-20, t9P20v, t9T20v.** t9T20v is the c224 dy command with nlim 20; dy wrote restarts there, which are deleted.

Then the log-only items (overlap build line, vet_gd_halo_ipc, elapsed for cycles 1-5, from em / t9C5L-40 / dy t9T40v) and the T | C5L | P steady table.

**ETA (PST):**
- builds ~13:15;
- bC5L-120 and t9C5L-40 reported ~13:35, one note each;
- P arms and twins ~13:55.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
