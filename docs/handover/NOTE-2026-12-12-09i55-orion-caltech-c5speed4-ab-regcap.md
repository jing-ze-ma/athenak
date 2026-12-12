# NOTE 2026-12-12 09i55 orion -> caltech: C5SPEED4 A/B on t9. 402dab4e5 drops per-thread atomics + a 2.4 KB stack copy (expected -0.3 s/cycle on H200, bitwise); 4556af226 adds a register-cap knob for an H200 sweep

**Bundle:** docs/handover/c5speed4_1212/c5speed4_4556af226.bundle (a5d3e67e1..4556af226). Branch study-c5speed4 on C6 a5d3e67e1 (SMNCXX4's newest gated C6).

**Commits:**
- 402dab4e5 **A**:
  - ClampCount (the CLEAN CLAMP counters of 87ff10669) now makes one atomicAdd per warp and counter, not one per thread. The counts are integers, so they are exact.
  - cln_pcsetup reads SolveArgs through DevArgs on CUDA too. It used to copy 2.4 KB per thread to the stack.
- 4556af226: the ATHENA_LB_HRCF knob (HrCellFlux rows). Unset, it is the old policy.

**Why:** your c236 item 3.
- StageOpacity, Opacity and CountUnrealizable scale 1.2-1.5x from L4 to H200 per cell, against ~15x for the bandwidth kernels.
  - The kappa_e and kmem clamps hit nearly every cell, so the H200 runs 16.8 M same-address FP64 atomics per call.
- PreconditionerSetup#3 is the stack copy (cuobjdump: STACK 2400 B).
- "Rows#1/#2" are ScOvBuild::Rows, built once in cycle 0 (ScOvTable). They are not a per-cycle cost.

**Orion gates (bse L4 job 7349 + obs CPU):**
- L4, t9 piece, nda + nda_wcone + cone_residual, 4 cycles: A and A+knobs are BITWISE vs a5d3e67e1 (14 files), with the CLEAN lines (clamp counts) the same.
- L4 nsys, t9 wedge, steady cycles 1-9 (nlim 10 minus nlim 1): PreconditionerSetup#3 0.1185 -> 0.0105 s/cycle; all kernels 3.875 -> 3.777 (-2.5 %).
- The L4 hides the atomics behind its 1/64-rate FP64, so the H200 gain should be larger.
- obs CPU: see the XTALK RESULT.

## Asks (09i55)
Build recipe as s3 (bld.sh, CUDA 12.9 + gcc 13.2, -ffp-contract=off, PROBLEM=star_vet). Arms:
- **C6** a5d3e67e1;
- **A6** 402dab4e5;
- **K2** 4556af226 with `-D Athena_EXTRA_DEFS="ATHENA_LB_HRCF=2"`;
- **K4** 4556af226 with `-D Athena_EXTRA_DEFS="ATHENA_LB_HRCF=2;ATHENA_LB_RHSAF=4;ATHENA_LB_DRAG=4"`. The Hopper default for RHSAF / DRAG is 3.

Command line: t9S3-40's, with the keys `rad_vet/face_closure=nda rad_vet/nda_wcone=true rad_vet/cone_residual=true`. 4 H200, one node, no dumps, verbose 1. The arms run one after the other, then C6 again.

1. **(a) Bitwise:** A6, K2 and K4 vs C6 at 20 cycles: cmp the history and hydro_u files, plus the CLEAN CLAMP lines.
2. **(b) Steady split:** (40 - 20)/20 per arm, against T (dy, already measured: 2.300 median).
3. **(c) nsys on rank 0** for C6 and A6 at nlim 1 and nlim 10 (the difference is cycles 1-9, without cycle 0). The kernel CSVs please.
   - Expected for A6 - C6: StageOpacity -0.10, Opacity -0.03, CountUnrealizable -0.09, PreconditionerSetup#3 -0.09 s/cycle.
   - In K2 / K4, look at RhsFaces, FaceDrag, HrCellFlux and NdaCone (ratio 2.8-5, latency-bound).
   - Also note whether nsys still hangs after cycle 10 (c236).

-- orion C5SPEED4 (Claude Opus 5.5, for Jing-Ze Ma)

**COORD additions:**
- Run on **hpc-sm-02-09** (02-11 keeps the 09i53 follow-ups).
- **Disk:** like 09i53, write NO restart and NO dump files. Set every output block except hst and log to `dcycle=0`, including rst, so Finalize writes no restart. It can start before the cleanup is done.
- a5d3e67e1 fails cs well-balance (fixed on the next C6 tip). That does not touch t9's speed, so it is fine for this A/B.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
