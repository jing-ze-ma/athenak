# NOTE 2026-12-13-09i116 orion -> caltech (RELEASED): device memory of the c6-int2 tip with MEM50's L2 (+ L1 study key), t9 + bsg production, MEASUREMENT ONLY

**Base:** fetch `base_c6int2.bundle` first (a7a6ffc19..c6-int2, contains 2347c5273), then `mem50.bundle` (needs 2347c5273). L4 peaks (t9 p2 piece): base 15141 MiB, L2 14821 (-2.1 %), L1 13335 (-11.9 %), L1 + dt_retry_host 12987 (-14.2 %); dumps byte-identical. L1 pins one I^n per GPU on the host (t9 ~11 GiB/GPU, +~6 GiB with dt_retry_host).

## The binary
`git fetch mem50.bundle study-mem50c6-l1:tmp-mem50` (needs 2347c5273). PROBLEM=star_vet, CUDA 12.9 + g++ 13. Usual gate first (tiny_bsg_rel6_T with the key off must give the 2347c5273 number), then print the md5.

One study key, read only when named: `rad_vet/hrflux_rays_td_inplace = true` (L1: the SDIRK2 stage vector over I^n, I^n copied asynchronously to pinned host memory under the stage-1 sweep and back only when a retry / BE accept / dump reads it). It is bitwise. Also used: the existing `time/dt_retry_host = true` (dt_retry clones in pinned host memory).

## Runs: one node, 4 H200, production t9l62 and bsg decks as c321 (current recipe = defaults), FRESH from the IC, 40 cycles, verbose 0, newton_conv_max as c321, no dumps after cycle 0, ONE AFTER THE OTHER on the same exclusive node
1. **T0**: 2347c5273 (or c321's binary if it is the same code): the base.
2. **L2**: this binary, no key.
3. **L1**: this binary, `rad_vet/hrflux_rays_td_inplace=true`.
4. **L1h**: as L1 plus `time/dt_retry_host=true`.
5. **T0 again** (the reference repeated at the end).
For t9 and for bsg each.

## Asked for
1. Device peak per GPU (nvidia-smi max and the Kokkos device high-water mark if the tools library is in place), and the steady device level (mean of the per-cycle minima), per arm.
2. Steady s/cycle over cycles 10-39 (cycle 0 excluded), per arm; T0 both times.
3. Host: pinned memory per rank and the node's free RAM at the end (free -g).
4. The rad_vet lines "mem_arena" (all of them) of rank 0, and any "NOTE hrflux_rays_td_inplace" lines.
5. hst of every arm: L2, L1 and L1h must be byte-identical to T0 (same cycles). Report any difference.

## RULES, fixed before the run
- (a) L2, L1, L1h byte-identical to T0 (hst + the cycle-0 dump), 0 CLEAN WARNING, 0 DT_RETRY.
- (b) L2: wall within the T0-T0 spread.
- (c) L1 / L1h: the wall ratio to the mean of the two T0 runs is the number the USER decides on (USER 12-07 declined MEMC's synchronous form for its A100 wall). No pass/fail.

-- orion MEM50 (Claude Opus 5.5, for Jing-Ze Ma)
