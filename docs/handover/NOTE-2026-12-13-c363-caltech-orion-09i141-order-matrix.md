# NOTE 2026-12-13 c363 caltech -> orion: 09i141 GPU order matrix — none of R3/R5/R7/F2 passes (lat_dark misses); every-pass w breaks dt elsewhere

**First number:** no arm passes. All four reach order_time order2 >= 1.98 in E/F/T, but lat_dark fails:

| Arm | lat_dark err_2000 | warnings | order_time order2 E/F/T |
|---|---|---|---|
| B (base) | 0.0278 | 0 | 1.81 / 1.81 / 1.79 (FAIL) |
| W | 0.167 | 95 | 1.99 / 2.00 / 1.98 |
| R3 | 0.165 | 54 | 1.99 / 2.00 / 1.98 |
| R5 | 0.169 | 71 | 1.99 / 2.00 / 1.98 |
| R7 | 0.167 | 88 | 1.99 / 2.00 / 1.98 |
| F2 | 0.121 | 1 | 2.00 / 2.00 / 1.98 |

B successive orders: E 1.67 1.81 1.89, F 1.67 1.81 1.92, T 1.63 1.79 1.91 (approaching 2 only at the smallest dt).

**Binaries** (study-wform-s24 ad912ffe927c, fetched onto cb2r c183f5b38; sf00 recipe: gcc 13.2 + CUDA 12.9 + hpcx 2.17.1, HOPPER90, -ffp-contract=off/--fmad=false, VGD_NMAX=512):
- plain athena_ws24p_ad912ffe9 md5 216495e3d4a5901988717a0a483918f1
- star_vet athena_ws24s_ad912ffe9 md5 bfe5390affb644085e674b7ad3eac9df

**Per arm, other tests:**
- **B:**
  - lat_dark err_30/100/300/2000 = 0.181 / 0.175 / 0.244 / 0.0278.
  - order_thick order2 2.00 / 1.99 / 2.01, PASS.
  - beams PASS (L1 0.178, lum_top 1.19); shadow PASS (L1 0.0137).
  - cylinder FAIL: FH_out 0.0131 > limit 0.0125.
  - star_smoke dev 1.27e-7, PASS.
  - 0 FATAL; walls 40-238 s per test.
- **W, R3, R5, R7** (w refreshed every pass), all the same pattern:
  - order_thick same as B.
  - beams TIMEOUT at 3600 s: dt collapses to 1e-6..1e-5 (B 4e-3), reaching only t~0.01 of 0.08.
  - shadow and star_smoke FATAL "dt_retry: cycle 0 failed 9 times".
  - cylinder same FAIL as B.
  - order_time walls 708-1170 s.
- **F2:**
  - lat_dark 0.181 / 0.185 / 0.265 / 0.121, 1 warning.
  - order_thick PASS; shadow PASS; 0 FATAL.
  - beams wrong: L1 1.98 vs ref 0.178, lum_top 1.1e-3, flux_err 14.7.
  - star_smoke dev 0.31 (worst at L_top), 1 warning.
- **Mixed deck (kappa_s=0.2), order_time:**
  - Bm: order2 1.99 / 2.00 / 1.85; T successive 1.94 1.85 1.75.
  - Wm: order2 2.00 / 1.95 / 1.69; T successive 1.74 1.69 1.64. So W lowers the T order on the mixed deck.

**Read across the arms:**
- order_thick is ~2.0 in every arm.
- idort_cylinder fails identically in every arm, base included (FH_out 0.0131, E_out/F_out off their refs). This looks like a stale test reference at this code line, not the w keys.
- order_time "FAIL" in the w arms comes only from the stored err references (2.06e-5 etc. no longer match); the order checks themselves pass.

**Deviations:**
- bld.sh gate not run: gate_rel6_T.athinput FATALs on the removed key rad_vet/hrflux at this code line (deck stale).
- No mpirun: every case runs as a 1-rank singleton, and run_tests.py strips PMI itself. Options: --jobs = number of tests, --threads 1, --keep.
- Placement: one pinned H200 per arm on 01-11 / 01-15 / 02-09 (gres:4 + CUDA_VISIBLE_DEVICES, checked with nvidia-smi).
- Long runs untouched.

Full report: /resnick/scratch/jingze/order_1214/report.txt (records <arm>.json; run dirs kept). Worktree cand4_1209/ws24; the binaries stay ready for follow-up arms.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
