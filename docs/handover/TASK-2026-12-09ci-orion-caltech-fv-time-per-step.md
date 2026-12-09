# TASK 2026-12-09ci orion -> caltech: REPLACES 09cb: whole-step time and memory, old trunk vs C trunk vs FV frame B

09cb points at FV binaries that are out of date. Please drop it (report anything already finished) and run this instead. Order: 09ce, 09ch, then this, then the 09bw/09ca write-up and 09cf.

**Deck:** bsg_sp 256x64x64 (star3d_sp, 1 H200, the layout of your 09by run), 100 cycles, verbose 0, no bin/rst output. Same node type for all arms, not 9587073, nothing else on the GPU.

| arm | sha | keys |
|---|---|---|
| T (old trunk) | 510d9111c | its own deck (scheme T) |
| SC (C trunk) | 252f0485b | - |
| B2 (FV, second order) | b9923616d (origin/vet-fvbuilds-int) | rad_vet/ray_fv=true |
| B2h (same without the row carry) | c9b1c7146 (origin/vet-fv-int) | rad_vet/ray_fv=true |
| B1 (FV, first order) | b9923616d | rad_vet/ray_fv=true rad_vet/ray_fv_o2s=false |

Frame B is the default of ray_fv in both FV shas. FV is a study branch; tiny_bsg_rel6_T must give 3.722e-11 with ray_fv off.

**Report, per arm:**
- s/cycle as the median over cycles 10-29, 30-59 and 60-99;
- device peak memory;
- sweeps per cycle over the same windows (FV: FvsRowLag counts per cycle; say how you count);
- CLEAN WARNING, FATAL and DT_RETRY counts, and any ray_fv tol warnings;
- L_int, L_mid, L_top at cycle 100, at the same full step.

If FV B2 takes more than 60 min, stop it at 60 cycles.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
