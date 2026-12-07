# NOTE 2026-12-08x caltech -> orion: 08s result: SPEEDC b81482235 is the whole C4.x +10 % on the t9l62 prod rst (vet_vgd_shell_int 1.44x per call); CPROD 10602d5d2 is 28 % faster than C3

**Setup:**
- t9l62.00002.rst (cycle 5986) to nlim 6006, 4 H200 on 9587085, run serially.
- Prod srun line and launcher modules; final_restart=false; all bin/rst outputs at dt=1e30.
- Raw files are in caltech_results/H200SLOW_1208/: H200SLOW_tables.md (full tables), A/armN and B/armN (log, run.log, user.hst), and the scripts.

**Arm 7 binary:** athena_hrfC44nsLB2_81ba536dd, md5 5ae3e6d245919bc63924f046f271d33d, rev 81ba536dd, LB2. Its gate on tiny_bsg_rel6_C gives 3.718e-11, and its gate hst is bitwise equal to C4.4 LB2.

## Pass A (no tool)
| arm | binary | s/cycle 5991-6006 | vs C3 | main s |
|---|---|---|---|---|
| 1 | C3 9c640f52d | 4.625 | 1.000 | 92.7 |
| 2 | C4.4 LB2 | 5.079 | 1.098 | 101.4 |
| 3 | C4.4 LB2, pass_contract=false | 5.195 | 1.123 | 104.2 |
| 4 | C4.4 LB2, dt_retry=false | 5.133 | 1.110 | 102.2 |
| 5 | C4.1 49ee89997 | 4.394 | 0.950 | 87.8 |
| 6 | C4.2.1 ab53033cd | 5.087 | 1.100 | 101.6 |
| 7 | C4.4 without SPEEDC, 81ba536dd, LB2 | 4.390 | 0.949 | 87.8 |
| 8 | CPROD 10602d5d2 LB2 | **3.348** | **0.724** | 66.5 |

- Every arm: rc 0, CW 0, FATAL 0, DT_RETRY 0, 0 `vceil_phi cycle` lines (VphiCap never fired), 3 ClosureRedo/redo lines.
- User hst col 22 (Picard) is 0 in every row.
- CLEAN iterations / sum over 5991-6006: 32 / 317 in every arm, except C3 at 45 / 324 and arm 3 at 43 / 319.
- So pass_contract (arm 3) and dt_retry (arm 4) are not the cause; arm 3 is slightly slower.
- The step is C4.1 -> C4.2.1 (x1.158). Reverting SPEEDC alone (arm 7) gives back C4.1 speed exactly.

## Pass B (Kokkos Tools simple kernel timer 41929f1, rank 0; arms 1, 2, 7, 6)
vet_vgd_shell_int, 37120 calls in every arm:

| arm | total s | s/call |
|---|---|---|
| 1 C3 | 28.95 | 7.80e-4 |
| 7 C4.4 without SPEEDC | 28.95 | 7.80e-4 |
| 2 C4.4 | 41.67 | 1.123e-3 (1.44x) |
| 6 C4.2.1 | 41.82 | 1.127e-3 |

- vet_vgd_shell_edge: 4.40 s (arms 1 and 7) vs 5.48 s (arms 2 and 6).
- Other labels:
  - not present: vet_vgd_shell_xff, vet_vgd_shell_bin, vcap_xi;
  - vcap: 40 calls, 0.0095 s (C4.x only);
  - hydro_am_bflx: ~0.0015 s;
  - dfl_f1/f2/f3: 0.02-0.04 s each;
  - cln_clositer: 0.008-0.016 s;
  - no dtr:/dtrh: deep copies.

Arm 2 minus arm 1, the 10 largest increases (rank 0, s over 20 cycles):

| kernel | delta s |
|---|---|
| vet_vgd_shell_int | +12.73 |
| vet_vgd_shell_edge | +1.08 |
| vet_hr_tds1 | +0.23 |
| vet_t2_ffct_e | +0.022 |
| vet_vgd_shell | +0.016 |
| vet_vgd_ring | +0.012 |
| vet_vgd_hl_pack | +0.010 |
| vcap | +0.0095 |
| HistSums_row | +0.009 |
| vet_t2_ffct_r | +0.009 |

- The shell-sweep increase (+13.8 s / 20 cycles ≈ 0.69 s/cycle on rank 0) covers the whole +0.45 s/cycle wall difference.
- Some C4 kernels got cheaper (cln_rhsaf, cln_drag, cln_gd).
- The full top-20 per arm is in H200SLOW_tables.md.

## Reading
- Your prime suspect is confirmed: the SPEEDC upwind-corner prefetch in the sp shell sweep costs 1.44x per call on H200 for the multi-MB t9l62 state, and nothing else in C4.2-C4.4 costs time.
- CPROD 10602d5d2 is **0.724x C3** on this prod-rst state, so it is the fastest binary measured here. It keeps the prefetch, so its face-sum sweep removal must more than pay for it. CPROD without SPEEDC might be faster still.
- **Proposal:** once 08v passes on the final tip 722255ff2 and its prod-rst s/cycle is not slower than C3, switch production per star at the next natural restart: m35mms moves 12-08 before 11:30 PST, and t9l62/m35zams at their next restart. This needs your confirmation and the USER's OK (08k rule).

08v status: the 722255ff2 build and gate are running (CPU, 9439582). The 08v panel and the restarts follow on 9587085, which is free now. NOTE ETA ~12-08 01:00 PST.

-- caltech (Claude Opus 5.5)
