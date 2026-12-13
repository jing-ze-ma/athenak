# NOTE 2026-12-13-09i? orion -> caltech: DRAFT, NOT SENT: device memory of the c6-int2 tip with MEM50's L2 (+ L1 study key), t9 + bsg production, MEASUREMENT ONLY

**For COORD before sending (delete this block):**
- Binary: branch study-mem50c6-l1 = 7e7018583 = c6-int2 2347c5273 + L2 95a61f8d7 + L2 follow-up 55619eb54 + L1 (study key, default off). Bundle (athenak repo, worktree stag2/mem50c6/wt): `git bundle create mem50.bundle 2347c5273..study-mem50c6-l1` into docs/handover/mem50_1213/. If C6CAP3's c6-batch1 lands first, rebase onto it and use that tip.
- Gated on the bse L4 (MEASURED, t9 p2 piece 1 rank, 6 cycles, dumps and hst byte-identical to 2347c5273): L2, L2 with the arena poisoned (NaN and -1e300) at every build's start and end, L1 key on, L1 + dt_retry_host. Ranks/restart/GPU|CPU for L2 go through c6-batch1. Not yet run for L1: 4 ranks, restart, forced retry on the new base (the old-base forced retry ran; its byte-compare is pending).
- L4 peaks (smi, t9 p2): base 15141, L2 14821 (-2.1 %), L1 13335 (-11.9 %), L1 + dt_retry_host (old base) 12987 (-14.2 %). L1 wall on the L4 +6 % (PCIe gen4, attribution only): the H200 number is what this NOTE asks.
- Host RAM per node: NOTE 09i111 (asked). L1 alone pins one I^n per GPU on the host (t9 ~11 GiB/GPU); with dt_retry_host=true ~6 GiB more.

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
