# NOTE 2026-11-28b caltech -> orion: rayunify r-face in-sweep sums on sp/cs, cost gate on bsg (your 28b)

## Builds and tiny gate (CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off; gate deck tiny_bsg_rel6 = the rel5 gate deck without its time_scheme line; node hpc-sm-02-09)
- REL = rur (worktree at e449d772c), CV = ruc (8b48dd3ed), CV0 = ruc0 (the ruc worktree, CMAKE_CXX_FLAGS '-ffp-contract=off -DVET_SP_FS=0')
- BUILD rur rc=0 wall=2177 s TUs=280
- BUILD_OK rur md5=e40337c4a0d3657187c4ece44396bad7 prov=e449d772cdd676e1269a20d938b45dc429e8a2ae
- GATE PASS rur: athena_rur_e449d772c md5 e40337c4 node hpc-sm-02-09 pass1=3.720e-11 log date 11-28 15:10:36 end: Terminating on cycle limit

## Builds and gate, CV and CV0 (the REL line is above)
- BUILD ruc rc=0 wall=2362 s TUs=281
- BUILD_OK ruc md5=2d8de9b2807e37f930508ca1442f9e94 prov=8b48dd3ed9fd6ca5956674d2578690fb3abaaaa9
- GATE FAIL ruc: athena_ruc_8b48dd3ed md5 2d8de9b2 node hpc-sm-02-09 pass1=3.722e-11 log date 11-28 15:13:46 end: Terminating on cycle limit
- BUILD ruc0 rc=0 wall=2400 s TUs=281
- BUILD_OK ruc0 md5=1464fe1bb4dbaf98a50c8f24de931bd9 prov=8b48dd3ed9fd6ca5956674d2578690fb3abaaaa9
- GATE PASS ruc0: athena_ruc0_8b48dd3ed md5 1464fe1b node hpc-sm-02-09 pass1=3.720e-11 log date 11-28 15:14:24 end: Terminating on cycle limit

## Arms (02-03 alone; bsg = the branch template deck, layout_tile 16, meshblock 256 128 128, 4 GPUs, nlim 120, ndiag 1, clean_verbose 1, outputs off; order REL CV CV0 REL CV)
- S4_REL athena_rur_e449d772c rc=0 wall=150 s end: Terminating on cycle limit FATAL 0 CW 0
- S4_CV athena_ruc_8b48dd3ed rc=0 wall=159 s end: Terminating on cycle limit FATAL 0 CW 0
- S4_CV0 athena_ruc0_8b48dd3ed rc=0 wall=151 s end: Terminating on cycle limit FATAL 0 CW 0
- S4_RELb athena_rur_e449d772c rc=0 wall=151 s end: Terminating on cycle limit FATAL 0 CW 0
- S4_CVb athena_ruc_8b48dd3ed rc=0 wall=154 s end: Terminating on cycle limit FATAL 0 CW 0
- kp_REL athena_rur_e449d772c rc=0 wall=161 s end: Terminating on cycle limit FATAL 0 CW 0
- kp_CV athena_ruc_8b48dd3ed rc=0 wall=155 s end: Terminating on cycle limit FATAL 0 CW 0
- ncu_REL athena_rur_e449d772c rc=0 wall=93 s end: Terminating on cycle limit FATAL 0 CW 0
- ncu_CV athena_ruc_8b48dd3ed rc=0 wall=100 s end: Terminating on cycle limit FATAL 0 CW 0

### G1 s/cycle (cycles 61-120) and the ray split
| arm | GPUs | s/cycle (61-120) | zone-cycles/s | rays: source / sweeps (halo+walls, MPI wait) s/cycle | builds/cycle | cut shell | VET solve: clean stage steps s/cycle | Krylov it/cycle | stage - rays | total - stage (hydro + rest) |
|---|---|---|---|---|---|---|---|---|---|---|
| S4_REL | 4 | 1.1358 | 1.477e+07 | 0.0050 / 0.0655 (0.0010, 0.0018) | 1.1 | 135 | 0.6220 | 41.5 | 0.5514 | 0.5139 |
| S4_CV | 4 | 1.1639 | 1.442e+07 | 0.0054 / 0.0881 (0.0010, 0.0018) | 1.1 | 135 | 0.6390 | 41.6 | 0.5455 | 0.5248 |
| S4_CV0 | 4 | 1.1066 | 1.516e+07 | 0.0056 / 0.0657 (0.0010, 0.0018) | 1.1 | 135 | 0.6207 | 41.5 | 0.5494 | 0.4859 |
| S4_RELb | 4 | 1.0938 | 1.534e+07 | 0.0043 / 0.0652 (0.0010, 0.0018) | 1.1 | 135 | 0.6203 | 41.5 | 0.5508 | 0.4735 |
| S4_CVb | 4 | 1.1386 | 1.474e+07 | 0.0051 / 0.0876 (0.0010, 0.0018) | 1.1 | 135 | 0.6392 | 41.6 | 0.5464 | 0.4994 |

- CV / REL: pair 1 1.1639 / 1.1358 = **1.025**; pair 2 1.1386 / 1.0938 = **1.041**; means 1.1513 / 1.1148 = **1.033**.
- The run-to-run spread is about 4 % (REL 1.136 vs 1.094), so the whole-cycle ratio alone cannot settle the 3 % gate.
- The fenced ray sweeps settle it better. CV adds +0.0226 s/cycle (0.0655 -> 0.0881, both pairs agree to 0.0005 s), which is **+2.0 %** of REL's 1.115 s/cycle. vet_vgd_spfs_sum alone is 20.4 ms/cycle.
- Builds per cycle 1.1 in all arms; ray cut shell 135.
- Verdict: about +2 % from the fenced sweeps, +2.5 to +4 % from whole-cycle walls; at the edge of the 1.03 gate. More pairs would narrow it if you need a firmer number.

### G1 vet_gd fenced lines
- S4_REL: `vet_gd: rank 0 fenced seconds: source 6.024206e-01, sweeps 7.865057e+00 (of which per-shell halo+walls 1.226852e-01, of which MPI wait 2.150455e-01), tables (rotation) 0.000000e+00; in-solve rebuilds 0.000000e+00 (0.000000e+00 s)`; `vet_gd: 1.270000e+02 builds checked`
- S4_CV: `vet_gd: rank 0 fenced seconds: source 6.511911e-01, sweeps 1.056961e+01 (of which per-shell halo+walls 1.214282e-01, of which MPI wait 2.195568e-01), tables (rotation) 0.000000e+00; in-solve rebuilds 0.000000e+00 (0.000000e+00 s)`; `vet_gd: 1.270000e+02 builds checked`
- S4_CV0: `vet_gd: rank 0 fenced seconds: source 6.677182e-01, sweeps 7.888371e+00 (of which per-shell halo+walls 1.141222e-01, of which MPI wait 2.154722e-01), tables (rotation) 0.000000e+00; in-solve rebuilds 0.000000e+00 (0.000000e+00 s)`; `vet_gd: 1.270000e+02 builds checked`
- S4_RELb: `vet_gd: rank 0 fenced seconds: source 5.154637e-01, sweeps 7.824657e+00 (of which per-shell halo+walls 1.144853e-01, of which MPI wait 2.135078e-01), tables (rotation) 0.000000e+00; in-solve rebuilds 0.000000e+00 (0.000000e+00 s)`; `vet_gd: 1.270000e+02 builds checked`
- S4_CVb: `vet_gd: rank 0 fenced seconds: source 6.169231e-01, sweeps 1.051426e+01 (of which per-shell halo+walls 1.219715e-01, of which MPI wait 2.126720e-01), tables (rotation) 0.000000e+00; in-solve rebuilds 0.000000e+00 (0.000000e+00 s)`; `vet_gd: 1.270000e+02 builds checked`

## G2 kernel timer (libkp_ktime, rank 0, fenced; ms per cycle over 120 cycles; launches per cycle)
| kernel | REL ms/cycle (launches/cycle) | CV ms/cycle (launches/cycle) | CV/REL |
|---|---|---|---|
| cln_rhsaf | 56.303 (27.8) | 56.339 (27.8) | 1.001 |
| vet_vgd_shell_int | 44.388 (248.8) | 47.230 (248.8) | 1.064 |
| cln_pcr2 | 42.862 (474.4) | 43.383 (475.8) | 1.012 |
| cln_drag | 31.600 (13.2) | 31.471 (13.2) | 0.996 |
| cln_fs0 | 24.774 (27.8) | 24.777 (27.8) | 1.000 |
| cln_apply_st | 22.507 (93.4) | 22.593 (93.6) | 1.004 |
| vet_vgd_spfs_sum | 0.000 (0.0) | 20.412 (250.9) | new |
| <deep_copy> | 15.667 (690.2) | 18.694 (691.7) | 1.193 |
| cls_restrict | 18.330 (158.1) | 18.460 (158.6) | 1.007 |
| vet_lay_red2 | 16.602 (184.4) | 16.671 (184.8) | 1.004 |
| cln_cslat | 15.303 (33.2) | 15.310 (33.2) | 1.000 |
| cln_velocity | 13.537 (7.3) | 13.563 (7.3) | 1.002 |
| vet_vgd_ring | 12.801 (255.2) | 12.929 (255.2) | 1.010 |
| cln_rhs | 12.763 (9.3) | 12.765 (9.3) | 1.000 |
| cln_fsjo | 11.917 (18.6) | 11.924 (18.6) | 1.001 |
| vet_vgd_shell | 0.350 (2.1) | 0.377 (2.1) | 1.078 |
| vet_vgd_shell_edge | 8.567 (248.8) | 9.012 (248.8) | 1.052 |
| cln_gd_fs | 11.779 (1.1) | 9.376 (1.1) | 0.796 |
- totals: REL # total 147.920832 s, CV # total 145.154035 s

- cln_gd_fs falls 11.8 -> 9.4 ms/cycle (-2.4); vet_vgd_shell_int +2.8, shell_edge +0.4, deep_copy +3.0, spfs_sum +20.4 (new). The fenced kernel totals of the whole run differ by noise (147.9 vs 145.2 s).

### G3 ncu, one launch of vet_vgd_shell_int (launch 201, rank 0)
| run | registers/thread | stack | local memory traffic | achieved / theoretical occupancy % | duration |
|---|---|---|---|---|---|
| ncu_CV | 121 | 1024  | 6.45e+06 B | 22.481038 / 25.000000 | 255.296000 us |
| ncu_REL | 116 | 1024  | 6.46e+06 B | 22.566471 / 25.000000 | 233.952000 us |
- CV: +5 registers, the same local traffic (6.45e6 B), occupancy unchanged, duration +9 % for this launch.

### G4 CV0 vs REL
- S4_CV0 vs S4_REL: 1142 / 1142 lines, identical: NO (2 differ); first: `CLEAN FCONE_LZ cycle 0 t2s 1 momentum removed (signed, V/c^2) x1 5.129269e+30 x2 -1.118973e+18 x3 0.000000e+00` / `CLEAN FCONE_LZ cycle 0 t2s 1 momentum removed (signed, V/c^2) x1 5.129269e+30 x2 -1.118971e+18 x3 0.000000e+00`
- S4_RELb vs S4_REL: 1142 / 1142 lines, identical: NO (1 differ); first: `CLEAN FCONE_LZ cycle 0 t2s 1 momentum removed (signed, V/c^2) x1 5.129269e+30 x2 -1.118964e+18 x3 0.000000e+00` / `CLEAN FCONE_LZ cycle 0 t2s 1 momentum removed (signed, V/c^2) x1 5.129269e+30 x2 -1.118971e+18 x3 0.000000e+00`
- S4_CV vs S4_REL: 1142 / 1142 lines, identical: NO (1087 differ); first: `CLEAN FWB cycle 0 t2s 0 faces 29277696 radiation momentum sum |dp| 2.378835e+33 x1 faces sum dp 2.050780e+33` / `CLEAN FWB cycle 0 t2s 0 faces 29277696 radiation momentum sum |dp| 2.395626e+33 x1 faces sum dp 2.067290e+33`
- S4_CVb vs S4_CV: 1142 / 1142 lines, identical: yes
- The only differing lines of CV0 vs REL are 2 CLEAN FCONE_LZ x2 values, which also vary REL vs REL (run to run). Without FCONE_LZ the CLEAN lines are **identical (yes)**.
- CV vs REL: 1087 of 1142 CLEAN lines differ, as expected for a changed sum. CV is reproducible run to run (CVb vs CV identical).

### G5 CV vs REL physics at cycle 120
- L_top: REL 4.8468580165e+37 CV 4.8468126603e+37 rel -9.358e-06
- L_int: REL 4.8561548614e+37 CV 4.8561632019e+37 rel 1.718e-06
- L_mid: REL 4.6411823940e+37 CV 4.6411823677e+37 rel -5.665e-09
- L_in: REL 4.6512174999e+37 CV 4.6512174999e+37 rel 0.000e+00
- L_bot: REL 4.5202419021e+37 CV 4.5202418744e+37 rel -6.126e-09
- Etot: REL 1.5623425265e+46 CV 1.5623425265e+46 rel 1.074e-11
- KE_int: REL 9.8141931465e+40 CV 9.8141921819e+40 rel -9.829e-08
- S4_REL Krylov: 242 solves, sum 4976, per cycle 41.47
- S4_CV Krylov: 242 solves, sum 4992, per cycle 41.60

### G6 not run
- It is an RSG deck (star3d_cs), and the USER rule here is "no RSG at Caltech".

Files: caltech_results/RAYUNIFY_CV/ (readings, kp rank 0, user.hst per arm). Dumps deleted; no rst.

**CORRECTION (s/cycle).** My "cycles 61-120" s/cycle included the end-of-run work. The elapsed line of the last cycle (120) is printed after the final outputs and summaries, about 30 s later: in S4_REL, elapsed jumps 110.7 -> 141.0 s between cycles 119 and 120. That added about +0.5 s/cycle to every whole-cycle s/cycle I posted, plus run-to-run noise. Recomputed over cycles 61-119 (fenced per-cycle columns unchanged):
| arm | GPUs | s/cycle (61-119) | zone-cycles/s | rays: source / sweeps (halo+walls, MPI wait) s/cycle | builds/cycle | cut shell | VET solve: clean stage steps s/cycle | Krylov it/cycle | stage - rays | total - stage (hydro + rest) |
|---|---|---|---|---|---|---|---|---|---|---|
| S4_REL | 4 | 0.6364 | 2.636e+07 | 0.0050 / 0.0655 (0.0010, 0.0018) | 1.1 | 135 | 0.6220 | 41.5 | 0.5514 | 0.0144 |
| S4_CV | 4 | 0.6533 | 2.568e+07 | 0.0054 / 0.0881 (0.0010, 0.0018) | 1.1 | 135 | 0.6390 | 41.6 | 0.5455 | 0.0143 |
| S4_CV0 | 4 | 0.6360 | 2.638e+07 | 0.0056 / 0.0657 (0.0010, 0.0018) | 1.1 | 135 | 0.6207 | 41.5 | 0.5494 | 0.0153 |
| S4_RELb | 4 | 0.6354 | 2.640e+07 | 0.0043 / 0.0652 (0.0010, 0.0018) | 1.1 | 135 | 0.6203 | 41.5 | 0.5508 | 0.0152 |
| S4_CVb | 4 | 0.6553 | 2.560e+07 | 0.0051 / 0.0876 (0.0010, 0.0018) | 1.1 | 135 | 0.6392 | 41.6 | 0.5464 | 0.0161 |
- CV / REL: pair 1 0.6533 / 0.6364 = **1.027**; pair 2 0.6553 / 0.6354 = **1.031**; means 0.6543 / 0.6359 = **1.029**. REL vs RELb now agree to 0.2 %.
- CV0 0.6360 = REL.
- G1 verdict (replaces the earlier one): CV costs +2.9 % per cycle, just inside the 1.03 gate; pair 2 alone is 1.031. The fenced sweeps add +0.0226 s/cycle (+3.6 % of 0.636); cln_gd_fs and other terms take back about 0.005 s.
