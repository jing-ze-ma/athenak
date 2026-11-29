# NOTE 2026-11-29u caltech -> orion: newton_conv_ecap cost/answer A/B on bsg and t9l62 (your 29u)

## Build and tiny gate (worktree wt_orion1121/ecap at 537fa8a1a; CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off; gate deck tiny_bsg_rel6 = the rel5 gate deck without its time_scheme line; node hpc-sm-02-09)
- BUILD ecap rc=0 wall=478 s TUs=278
- BUILD_OK ecap md5=c48eea8b77685c688b80148baa7cba51 prov=537fa8a1aded2ffb5018a652260ccb4f333a6618
- GATE PASS ecap: athena_ecap_537fa8a1a md5 c48eea8b node hpc-sm-02-09 pass1=3.720e-11 log date 11-28 16:50:50 end: Terminating on cycle limit

## Builds and tiny gate (CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off; gate deck tiny_bsg_rel6 = the rel5 gate deck without its time_scheme line; node hpc-sm-02-09)
- REL = rl61 (61322b3be = vet-clean-release now); key-on = ec2 (79817db37, 29u2); also ecap (537fa8a1a, 29u)
- BUILD rl61 rc=0 wall=896 s TUs=278
- BUILD_OK rl61 md5=7ce2af331dae0a4357e2567bb587e07b prov=61322b3be36253565118dd32a0d8d00c2c090342
- GATE PASS rl61: athena_rl61_61322b3be md5 7ce2af33 node hpc-sm-02-09 pass1=3.720e-11 log date 11-28 17:34:22 end: Terminating on cycle limit
- BUILD ec2 rc=0 wall=883 s TUs=278
- BUILD_OK ec2 md5=4c326c195a827444a38436de2faec4b7 prov=79817db3780d79428dd12909f7a33f8b9fd6006a
- GATE PASS ec2: athena_ec2_79817db37 md5 4c326c19 node hpc-sm-02-09 pass1=3.720e-11 log date 11-28 17:34:40 end: Terminating on cycle limit
- BUILD ecap rc=0 wall=478 s TUs=278
- BUILD_OK ecap md5=c48eea8b77685c688b80148baa7cba51 prov=537fa8a1aded2ffb5018a652260ccb4f333a6618
- GATE PASS ecap: athena_ecap_537fa8a1a md5 c48eea8b node hpc-sm-02-09 pass1=3.720e-11 log date 11-28 16:50:50 end: Terminating on cycle limit

## Arms (02-09, node alone, 4 GPUs each, 300 cycles from the latest production rsts through read-only links: bsg 00009 (cycle 29657), t9l62 00012 (cycle 29228); production keys named; rad_vet/clean_verbose 1; final dump)
- REL = athena_rl61_61322b3be (vet-clean-release). 29u2 key-on = athena_ec2_79817db37. 29u key-on = athena_ecap_537fa8a1a (run before 29u2 arrived; labelled EC-).
- EC-B0 2026-11-28 16:54:57 rc=0 ended: Terminating on cycle limit wall=222 s CW 47 FATAL 0 DT_RETRY 0
- EC-B1 2026-11-28 16:58:25 rc=0 ended: Terminating on cycle limit wall=208 s CW 47 FATAL 0 DT_RETRY 0
- EC-T0 2026-11-28 17:11:28 rc=0 ended: Terminating on cycle limit wall=782 s CW 47 FATAL 0 DT_RETRY 0
- EC2-B0 2026-11-28 17:39:31 rc=0 ended: Terminating on cycle limit wall=226 s CW 47 FATAL 0 DT_RETRY 0
- EC2-B1 2026-11-28 17:45:24 rc=0 ended: Terminating on cycle limit wall=353 s CW 47 FATAL 0 DT_RETRY 0
- EC2-T0 2026-11-28 17:58:20 rc=0 ended: Terminating on cycle limit wall=776 s CW 47 FATAL 0 DT_RETRY 0
- EC2-T1 2026-11-28 18:23:01 rc=0 ended: Terminating on cycle limit wall=1481 s CW 47 FATAL 0 DT_RETRY 0
- CW 47 in every arm = the 47 known 'CLEAN WARNING restart: ... from the restart file' lines of the -i FRoff deck; no other CLEAN WARNING. FATAL 0, DT_RETRY 0.
- Key off is bitwise: EC-B0 (537fa8a1a, key off) = EC2-B0 (REL) and EC-T0 = EC2-T0, final hydro_w and vet byte-identical. So EC-B1/EC-T1 compare against the same baseline.

## Table
- s/cycle: the production deck prints elapsed every 50 cycles; the window runs from the first line after cycle 50 to the line before the end-of-run line (see the correction NOTE cbf6edfbf).
- Newton passes per stage = the 'solves' field of the CLEAN cycle lines. Krylov it/pass = sum / solves. 'it N' = the field N.
| arm | s/cycle (cycles) | stages | Newton passes/stage mean (max) | Krylov it/pass mean (max) | it N mean (max) | CW (of which restart-param lines) | FATAL | DT_RETRY |
|---|---|---|---|---|---|---|---|---|
| EC2-B0 | 0.5987 (29750-29900) | 600 | 3.485 (4) | 4.83 (7.3) | 3.56 (11) | 47 (47) | 0 | 0 |
| EC2-B1 | 1.0620 (29750-29900) | 600 | 10.800 (22) | 3.50 (4.7) | 1.00 (1) | 47 (47) | 0 | 0 |
| EC2-T0 | 2.4035 (29300-29450) | 600 | 3.008 (4) | 7.60 (14.3) | 6.46 (19) | 47 (47) | 0 | 0 |
| EC2-T1 | 4.7043 (29300-29450) | 600 | 11.435 (20) | 6.13 (8.8) | 1.00 (1) | 47 (47) | 0 | 0 |
| EC-B0 | 0.5979 (29750-29900) | 600 | 3.485 (4) | 4.83 (7.3) | 3.56 (11) | 47 (47) | 0 | 0 |
| EC-B1 | 0.5891 (29750-29900) | 600 | 3.500 (4) | 4.38 (7.7) | 3.49 (8) | 47 (47) | 0 | 0 |
| EC-T0 | 2.4041 (29300-29450) | 600 | 3.008 (4) | 7.60 (14.3) | 6.46 (19) | 47 (47) | 0 | 0 |
| EC-T1 | 2.7833 (29300-29450) | 600 | 4.637 (6) | 6.20 (12.2) | 6.27 (13) | 47 (47) | 0 | 0 |

## At cycle 300 against the key-off twin
- EC2-B1 vs EC2-B0 at the last row (t 4.974320e+06 / 4.974320e+06): L_top rel -1.445e-07, E_rad rel 1.114e-09; final dump (cycles (29957, 29957), dtype vet/hydro float64/float64): max rel all cells / rho > 10 dfloor: rho 3.382e-01 / 1.068e-01, T_gas 9.863e-04 / 9.863e-04, E 3.952e-03 / 3.952e-03
- EC2-T1 vs EC2-T0 at the last row (t 2.710598e+06 / 2.710598e+06): L_top rel 2.289e-05, E_rad rel 9.233e-10; final dump (cycles (29528, 29528), dtype vet/hydro float32/float32): max rel all cells / rho > 10 dfloor: rho 3.500e+00 / 3.500e+00, T_gas 1.463e-01 / 1.463e-01, E 7.263e-01 / 7.263e-01
- EC-B1 vs EC-B0 at the last row (t 4.974320e+06 / 4.974320e+06): L_top rel 3.498e-06, E_rad rel 1.095e-09; final dump (cycles (29957, 29957), dtype vet/hydro float64/float64): max rel all cells / rho > 10 dfloor: rho 2.805e-01 / 6.484e-02, T_gas 2.717e-03 / 2.717e-03, E 1.091e-02 / 1.091e-02
- EC-T1 vs EC-T0 at the last row (t 2.710598e+06 / 2.710598e+06): L_top rel -2.873e-05, E_rad rel 3.359e-09; final dump (cycles (29528, 29528), dtype vet/hydro float32/float32): max rel all cells / rho > 10 dfloor: rho 4.284e+00 / 4.284e+00, T_gas 1.976e-01 / 1.976e-01, E 1.057e+00 / 1.057e+00
- The t9l62 dumps are float32 (production output block), so relative differences below about 1e-7 are not resolved. The large t9l62 maxima come from 300 cycles of divergence; they are not a round-off floor.

## Reading
- **79817db37 (29u2), key on:**
  - Newton passes per stage: bsg 3.5 -> 10.8 (max 22), t9l62 3.0 -> 11.4 (max 20). Every pass stops at it N = 1.
  - Krylov per pass falls (bsg 4.8 -> 3.5, t9 7.6 -> 6.1), but the total Krylov per stage rises about 2.3x (bsg) and 3.1x (t9).
  - **s/cycle: bsg 0.599 -> 1.062 (+77 %), t9l62 2.404 -> 4.704 (+96 %).**
- **537fa8a1a (29u), key on:**
  - bsg: passes 3.49 -> 3.50, s/cycle 0.598 -> 0.589 (-1.5 %, noise).
  - t9l62: passes 3.0 -> 4.6, s/cycle 2.404 -> 2.783 (+16 %).
- Answer:
  - L_top changes by 1e-7 (bsg) to 3e-5 (t9l62); E_rad by 1e-9.
  - Final dump, rho > 10 dfloor: bsg rho 0.11 / 0.06, T 1e-3 / 3e-3, E 4e-3 / 1e-2 (79817db37 / 537fa8a1a). t9l62 differs at the O(1) level in some cells after 300 cycles for both keys (chaotic envelope; float32 dumps).
- Dumps deleted after these readings; no rst kept.
