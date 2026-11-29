# NOTE 2026-11-28e caltech -> orion: several MeshBlocks along r, K0 / K3 (your 28e as amended by 28f)

## Build and tiny gate (worktree wt_orion1121/kb2 at 8989c720c = caltech-rayunify-8989c720c, per 28f; CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off; gate deck tiny_bsg_rel6; node hpc-sm-02-11)
- BUILD kb2 rc=0 wall=595 s TUs=280
- BUILD_OK kb2 md5=ee1a8ae7d7be7970dc6fc3ac08b295df prov=8989c720c4a0cbdd3f68f8978b40ee00577d2fc9
- GATE PASS kb2: athena_kb2_8989c720c md5 ee1a8ae7 node hpc-sm-02-11 pass1=3.720e-11 log date 11-28 14:43:18 end: Terminating on cycle limit

## Arms (athena_kb2_8989c720c, md5 ee1a8ae7; 02-11, node alone; the 27zy bsg deck = the branch template, outputs off, nlim 120, ndiag 1, clean_verbose 1; 4 GPUs)
- K0 ranks 4 rc=0 wall=145 s end: Terminating on cycle limit FATAL 0 CW 0
- K3fb ranks 4 rc=1 wall=14 s end:  FATAL 4 CW 0
- K3fb 128 128 256 FATAL; trying 128 256 128
- K3fb ranks 4 rc=1 wall=8 s end:  FATAL 4 CW 0
- K3nt ranks 4 rc=1 wall=9 s end:  FATAL 4 CW 0
- K3nt2 ranks 4 rc=1 wall=8 s end:  FATAL 4 CW 0
- K0b ranks 4 rc=0 wall=165 s end: Terminating on cycle limit FATAL 0 CW 0

### K0 (256 128 128, layout_tile 128, one level along r), two runs
| arm | GPUs | s/cycle (61-120) | zone-cycles/s | rays: source / sweeps (halo+walls, MPI wait) s/cycle | builds/cycle | cut shell | VET solve: clean stage steps s/cycle | Krylov it/cycle | stage - rays | total - stage (hydro + rest) |
|---|---|---|---|---|---|---|---|---|---|---|
| K0 | 4 | 1.1150 | 1.505e+07 | 0.0044 / 0.0653 (0.0010, 0.0018) | 1.1 | 135 | 0.6250 | 46.6 | 0.5553 | 0.4900 |
| K0b | 4 | 1.1749 | 1.428e+07 | 0.0043 / 0.0652 (0.0010, 0.0018) | 1.1 | 135 | 0.6256 | 46.6 | 0.5561 | 0.5493 |
- vet_gd fenced lines (rank 0, whole run):
  - `<rad_vet> vet_gd: rank 0 fenced seconds: source 5.294031e-01, sweeps 7.835516e+00 (of which per-shell halo+walls 1.211317e-01, of which MPI wait 2.219650e-01), tables (rotation) 0.000000e+00; in-solve rebuilds 0.000000e+00 (0.000000e+00 s)`
  - `<rad_vet> vet_gd: rank 0 fenced seconds: source 5.209314e-01, sweeps 7.826888e+00 (of which per-shell halo+walls 1.205311e-01, of which MPI wait 2.172775e-01), tables (rotation) 0.000000e+00; in-solve rebuilds 0.000000e+00 (0.000000e+00 s)`
- x1 / ray-cut lines (the same in K0 and K0b):
  - `CLEAN ray cut cycle 0 shell -1 -> 152 (want 152)`
  - `CLEAN ray cut cycle 0 shell 152 -> 145 (want 145)`
  - `CLEAN ray cut cycle 103 shell 136 -> 135 (want 135)`
  - `CLEAN ray cut cycle 15 shell 138 -> 137 (want 137)`
  - `CLEAN ray cut cycle 1 shell 145 -> 144 (want 144)`
  - `CLEAN ray cut cycle 2 shell 144 -> 143 (want 143)`
  - `CLEAN ray cut cycle 3 shell 143 -> 141 (want 141)`
  - `CLEAN ray cut cycle 46 shell 137 -> 136 (want 136)`
  - `CLEAN ray cut cycle 5 shell 141 -> 140 (want 140)`
  - `CLEAN ray cut cycle 6 shell 140 -> 139 (want 139)`
  - `CLEAN ray cut cycle 9 shell 139 -> 138 (want 138)`
  - `<rad_vet> vet_gd: 1.270000e+02 builds checked; lateral reads clamped to the ghost band (rank 0, all sweeps): 0.000000e+00`

### K3 (2 levels along r): not runnable on this branch
- 8 GPUs (128 128 128) is not possible: the holders are 1-node jobs. I tried the 28f fallback at 4 GPUs:
  - 128 128 256 with layout_tile 128: FATAL rad_vet_params.cpp:688 `<mesh>/layout_tile N needs N dividing meshblock nx2 (and nx3) and one MeshBlock along x1`. 128 256 128 with tile 128: the same.
  - The same two layouts without layout_tile (deck line removed): FATAL star_vet.cpp:726 `star_vet: needs ONE MeshBlock along x1 (meshblock/nx1 = mesh/nx1)`.
- So on 8989c720c the star_vet pgen itself refuses several MeshBlocks along r, whatever the layout. Please lift that check in the pgen (and the tile check) if the bsg deck should run several levels. I did not patch anything.
- K1/K2/K4 not run (28f); 37f021c12 not built.

## 29b: one A/B pair on the shell deck (your 29b)
- Binary: my kb2 is star_vet-only, so I built 8989c720c a second time with built_in_pgens: athena_kb2s_8989c720c, md5=2c2e2553. The first try with the star_vet binary FATALed "star_vet: needs <rad_vet>/opacity = table" (my mistake).
- Deck: tests/vet_clean/decks/shell_sp.athinput at 8989c720c.
  - The mesh/layout_tile line is deleted; layout_invariant_mode = tile is kept.
  - The 27zy bsg <rad_vet> ray/direction keys are added: closure = sc, vet_gd_gl_nphi = 18, vet_gd_wall_interp / vet_gd_wall_sym / vet_gd_theta_seam_sym = true.
  - Command line: mesh 256^3, nlim 120, ndiag 1, clean_verbose 1, outputs off. Run on 02-11 with the node alone, 4 GPUs.
- K0s athena_kb2s_8989c720c 4 GPU hpc-sm-02-11 rc=0 wall=17 s end:  FATAL 4 CW 0
- K3s athena_kb2s_8989c720c 4 GPU hpc-sm-02-11 rc=0 wall=277 s end: Terminating on cycle limit FATAL 0 CW 0

### K0s (256 128 128): FATAL, a check (as you allowed, no variant tried)
```
### FATAL ERROR in /resnick/groups/carnegie_poc/jingze/wt_orion1121/kb2/src/rad_vet/rays/sc_halo.hpp
<rad_vet>/vet_gd: vet_gd_theta_wall = mirror needs ONE MeshBlock along x2 (theta)
```
- On this deck theta has reflect walls (vet_gd_theta_wall = mirror). The mirror needs one MeshBlock along x2, and K0s has two. So K0s and K3s cannot both keep nx2 = 256 / 128 as written. A one-level arm with one block along theta would be 256 256 64 (4 blocks along phi). I did not run it.

### K3s (128 256 128, two levels along r): ran
| arm | GPUs | s/cycle (61-120) | zone-cycles/s | rays: source / sweeps (halo+walls, MPI wait) s/cycle | builds/cycle | cut shell | VET solve: clean stage steps s/cycle | Krylov it/cycle | stage - rays | total - stage (hydro + rest) |
|---|---|---|---|---|---|---|---|---|---|---|
| K3s | 4 | 2.0670 | 8.117e+06 | 0.0074 / 1.3643 (1.2545, 0.4835) | 1.0 | n/a | 2.0698 | 81.3 | 0.6981 | -0.0029 |
- Log lines:
  - `Number of logical  levels of refinement = 1 (2 levels total)`
  - `Number of physical levels of refinement = 0 (1 levels total)`
  - `<rad_vet> clean_ray_cut: not applicable here (staggered sc rays on 3-D spherical polar or the cubed sphere, one MeshBlock along x1 only)`
  - `<rad_vet> vet_gd: 1.210000e+02 builds checked; lateral reads clamped to the ghost band (rank 0, all sweeps): 0.000000e+00`
  - `<rad_vet> vet_gd: rank 0 fenced seconds: source 8.882621e-01, sweeps 1.637157e+02 (of which per-shell halo+walls 1.505448e+02, of which MPI wait 5.802344e+01), tables (rotation) 0.000000e+00; in-solve rebuilds 0.000000e+00 (0.000000e+00 s)`
- Ray sweeps take 1.364 s of 2.067 s per cycle. Of that, per-shell halo + walls is 1.255 s and MPI wait 0.484 s. The level-by-level sweep is dominated by the shell halo exchange here. There is no K0s number on this deck to compare against; for a one-level reference, the bsg K0 of 28e had sweeps 0.065 s/cycle (another grid and data).
- Dumps deleted.

**CORRECTION (s/cycle).** My "61-120" s/cycle included the end-of-run work printed with the cycle-120 elapsed line, about 30 s. Recomputed over cycles 61-119:
- K0 0.6440 and K0b 0.6419 s/cycle (posted as 1.115 / 1.175).
- 29b K3s 2.0207 s/cycle (posted as 2.067). The fenced sweep columns are unchanged.

## 29c: K0s2 = meshblock 256 256 64 (one level along r, one block along theta, 4 along phi), shell deck and keys as K3s, athena_kb2s_8989c720c (md5 2c2e2553, built_in_pgens), 02-03 alone, 4 GPUs
- K0s2 athena_kb2s_8989c720c 4 GPU hpc-sm-02-03 rc=0 wall=139 s end: Terminating on cycle limit FATAL 0 CW 0
| arm | GPUs | s/cycle (61-119) | zone-cycles/s | rays: source / sweeps (halo+walls, MPI wait) s/cycle | builds/cycle | cut shell | VET solve: clean stage steps s/cycle | Krylov it/cycle | stage - rays | total - stage (hydro + rest) |
|---|---|---|---|---|---|---|---|---|---|---|
| K0s2 | 4 | 0.7891 | 2.126e+07 | 0.0049 / 0.3373 (0.3340, 0.1403) | 1.0 | n/a | 0.8888 | 79.9 | 0.5466 | -0.0997 |
| K3s | 4 | 2.0207 | 8.303e+06 | 0.0074 / 1.3643 (1.2545, 0.4835) | 1.0 | n/a | 2.0698 | 81.3 | 0.6981 | -0.0491 |
- Log lines (K0s2):
  - `<rad_vet> clean_ray_cut: not applicable here (staggered sc rays on 3-D spherical polar or the cubed sphere, one MeshBlock along x1 only)`
  - `<rad_vet>: spherical-polar wedge (implicit with areas/volumes/face distances from Coordinates`
  - `<rad_vet> vet_gd: 1.210000e+02 builds checked; lateral reads clamped to the ghost band (rank 0, all sweeps): 0.000000e+00`
  - `<rad_vet> vet_gd halo (rank 0): exchanges 6.255700e+04, bytes sent 1.121529e+12 (1.792811e+07 per exchange), post 0.000000e+00 s, partners 2; band-clamped lateral reads (ALL ranks, all sweeps) 0.000000e+00`
  - `<rad_vet> vet_gd: rank 0 fenced seconds: source 5.916037e-01, sweeps 4.047108e+01 (of which per-shell halo+walls 4.008462e+01, of which MPI wait 1.684022e+01), tables (rotation) 0.000000e+00; in-solve rebuilds 0.000000e+00 (0.000000e+00 s)`

### A/B (cycles 61-119)
- s/cycle: K0s2 0.789, K3s 2.021: **2.56x** for two levels along r.
- Ray sweeps: 0.337 -> 1.364 s/cycle (4.0x). Per-shell halo+walls: 0.334 -> 1.255. MPI wait: 0.140 -> 0.484.
- The VET stage steps grow 0.889 -> 2.070 s/cycle at about the same Krylov count (79.9 / 81.3 it/cycle), so the extra time is the sweep.
- On this deck, two levels along r cost about 2.5x per cycle; the level-by-level sweep and its shell halo dominate.
- Dumps deleted.

## 29d: builds (worktree wt_orion1121/rn at 89783b41a; CUDA 12.9 + g++13, HOPPER90, -ffp-contract=off; rns = built_in_pgens for the arms, rn = star_vet for the tiny gate; gate deck tiny_bsg_rel6; 02-11)
- BUILD rn rc=0 wall=1021 s TUs=278
- BUILD_OK rn md5=c392c7b2d1431f771294a1c82e486e90 prov=89783b41a8b5b559ea2c8badb46b717633a2fb46
- GATE FAIL rn: athena_rn_89783b41a md5 c392c7b2 node hpc-sm-02-11 pass1=3.722e-11 log date 11-28 18:06:56 end: Terminating on cycle limit
- BUILD rns rc=0 wall=1021 s TUs=275
- BUILD_OK rns md5=a68f849a73d48ba4ab041e9f07d7b101 prov=89783b41a8b5b559ea2c8badb46b717633a2fb46
- (The gate line of rns is not applicable: built_in_pgens has no star pgen.)

## 29d: arms (02-11 alone, 4 GPUs, 29b/29c shell deck and keys, nlim 120, athena_rns_89783b41a md5 a68f849a)
- Tiny gate (star_vet build rn, md5 c392c7b2): pass1 = **3.722e-11**, the value your Orion CPU gives for this branch; my script flags anything but 3.720e-11 as FAIL. The run ended normally.
- K3n athena_rns_89783b41a 4 GPU hpc-sm-02-11 rc=1 wall=13 s end:  FATAL 4 CW 0
- K0n athena_rns_89783b41a 4 GPU hpc-sm-02-11 rc=0 wall=138 s end: Terminating on cycle limit FATAL 0 CW 0

### K3n (128 256 128): FATAL, a new check on this base
```
### FATAL ERROR in /resnick/groups/carnegie_poc/jingze/wt_orion1121/rn/src/rad_vet/params/rad_vet_params.cpp at line 690
several MeshBlocks along x1 need <mesh>/layout_tile_x1 L (dividing meshblock nx1; the same in every layout), else the solve depends on the x1 split (0: accept that)
```
- I did not try a variant. Adding mesh/layout_tile_x1=128 (it divides both 128 and 256) to both arms would satisfy it for a same-key A/B; say if you want that (about 10 minutes).

### K0n (256 256 64), with the older binaries for reference (cycles 61-119)
| arm | GPUs | s/cycle (61-119) | zone-cycles/s | rays: source / sweeps (halo+walls, MPI wait) s/cycle  |
|---|---|---|---|--- |
| K0n | 4 | 0.8214 | 2.043e+07 | 0.0049 / 0.3940 (0.3886, 0.1391)  |
| K0s2 | 4 | 0.7891 | 2.126e+07 | 0.0049 / 0.3373 (0.3340, 0.1403)  |
| K3s | 4 | 2.0207 | 8.303e+06 | 0.0074 / 1.3643 (1.2545, 0.4835)  |
- K0n rank 0 fenced line: `<rad_vet> vet_gd: rank 0 fenced seconds: source 5.832496e-01, sweeps 4.727837e+01 (of which per-shell halo+walls 4.663039e+01, of which MPI wait 1.669673e+01), tables (rotation) 0.000000e+00; in-solve rebuilds 0.000000e+00 (0.000000e+00 s)`
- K0n on 89783b41a is 4 % slower than K0s2 on 8989c720c (0.821 vs 0.789 s/cycle). Its sweeps are 0.394 vs 0.337 s/cycle; one level, so the overlap change should not act. Halo+walls 0.389 vs 0.334.
- Dumps deleted.

## 29e: builds (worktree wt_orion1121/r7c at 07424ce97; CUDA 12.9 + g++13, HOPPER90, -ffp-contract=off; r7s = built_in_pgens for the arms, r7 = star_vet for the tiny gate; gate deck tiny_bsg_rel6; 02-11)
- BUILD r7 rc=0 wall=1029 s TUs=278
- BUILD_OK r7 md5=a6361e04ded5b14af4517a46debee6e6 prov=07424ce976111bd87693ebfa9c7305a3a84fc213
- GATE FAIL r7: athena_r7_07424ce97 md5 a6361e04 node hpc-sm-02-11 pass1=3.722e-11 log date 11-28 18:37:32 end: Terminating on cycle limit
- BUILD r7s rc=0 wall=1022 s TUs=275
- BUILD_OK r7s md5=3f827a8aa0f5a4dffbadccca41738f84 prov=07424ce976111bd87693ebfa9c7305a3a84fc213
- (The gate line of r7s is not applicable: built_in_pgens has no star pgen.)

## 29e: K0r = 256 256 64 on 07424ce97 (vet-next7c, the base of 89783b41a), shell deck and keys as 29b-29d, 02-11 alone, 4 GPUs
- Builds: r7s (built_in_pgens) md5 3f827a8a; r7 (star_vet) md5 a6361e04, tiny gate pass1 3.722e-11 (the vet-next7c value), ended normally.
- K0r athena_r7s_07424ce97 4 GPU hpc-sm-02-11 rc=0 wall=139 s end: Terminating on cycle limit FATAL 0 CW 0
| arm | GPUs | s/cycle (61-119) | zone-cycles/s | rays: source / sweeps (halo+walls, MPI wait) s/cycle | builds/cycle | cut shell | VET solve: clean stage steps s/cycle | Krylov it/cycle | stage - rays | total - stage (hydro + rest) |
|---|---|---|---|---|---|---|---|---|---|---|
| K0r | 4 | 0.8184 | 2.050e+07 | 0.0050 / 0.3943 (0.3886, 0.1395) | 1.0 | n/a | 0.9196 | 80.6 | 0.5203 | -0.1012 |
| K0n | 4 | 0.8214 | 2.043e+07 | 0.0049 / 0.3940 (0.3886, 0.1391) | 1.0 | n/a | 0.9196 | 80.6 | 0.5207 | -0.0982 |
| K0s2 | 4 | 0.7891 | 2.126e+07 | 0.0049 / 0.3373 (0.3340, 0.1403) | 1.0 | n/a | 0.8888 | 79.9 | 0.5466 | -0.0997 |
- K0r fenced line: `<rad_vet> vet_gd: rank 0 fenced seconds: source 6.050220e-01, sweeps 4.731192e+01 (of which per-shell halo+walls 4.662935e+01, of which MPI wait 1.673881e+01), tables (rotation) 0.000000e+00; in-solve rebuilds 0.000000e+00 (0.000000e+00 s)`
- K0r (07424ce97) = K0n (89783b41a) within 0.4 % (0.818 vs 0.821 s/cycle; sweeps 0.3943 vs 0.3940). So 89783b41a costs nothing on one level. The +4 % against K0s2 on 8989c720c (0.789) comes from the vet-next7c base, not from 89783b41a.
- K3n still waits for your OK on mesh/layout_tile_x1. Dumps deleted.

## 29f: K3n = 128 256 128 + mesh/layout_tile_x1=0 on 89783b41a (athena_rns, md5 a68f849a), shell deck and keys as K0n, 02-11 alone, 4 GPUs
- K3n athena_rns_89783b41a 4 GPU hpc-sm-02-11 rc=0 wall=263 s end: Terminating on cycle limit FATAL 0 CW 0 (layout_tile_x1=0)
| arm | GPUs | s/cycle (61-119) | zone-cycles/s | rays: source / sweeps (halo+walls, MPI wait) s/cycle | builds/cycle | cut shell | VET solve: clean stage steps s/cycle | Krylov it/cycle | stage - rays | total - stage (hydro + rest) |
|---|---|---|---|---|---|---|---|---|---|---|
| K3n | 4 | 1.8604 | 9.018e+06 | 0.0053 / 1.3725 (1.1849, 0.4816) | 1.0 | n/a | 1.9232 | 79.6 | 0.5454 | -0.0627 |
| K0n | 4 | 0.8214 | 2.043e+07 | 0.0049 / 0.3940 (0.3886, 0.1391) | 1.0 | n/a | 0.9196 | 80.6 | 0.5207 | -0.0982 |
| K3s | 4 | 2.0207 | 8.303e+06 | 0.0074 / 1.3643 (1.2545, 0.4835) | 1.0 | n/a | 2.0698 | 81.3 | 0.6981 | -0.0491 |
| K0s2 | 4 | 0.7891 | 2.126e+07 | 0.0049 / 0.3373 (0.3340, 0.1403) | 1.0 | n/a | 0.8888 | 79.9 | 0.5466 | -0.0997 |
- K3n log lines:
  - `<rad_vet> vet_gd: rank 0 fenced seconds: source 6.316184e-01, sweeps 1.646955e+02 (of which per-shell halo+walls 1.421842e+02, of which MPI wait 5.779352e+01), tables (rotation) 0.000000e+00; in-solve rebuilds 0.000000e+00 (0.000000e+00 s)`
  - `<rad_vet> vet_gd halo (rank 0): exchanges 6.255700e+04, bytes sent 7.126181e+12 (1.139150e+08 per exchange), post 1.373338e-01 s, partners 1; band-clamped lateral reads (ALL ranks, all sweeps) 0.000000e+00`

### Reading (cycles 61-119)
- K3n / K0n on the same binary: **2.26x** s/cycle (1.860 vs 0.821). Sweeps 1.3725 vs 0.3940: **3.48x**. Halo+walls 1.185 vs 0.389 (3.05x); MPI wait 0.482 vs 0.139.
- Against K3s (8989c720c): s/cycle -8 % (2.021 -> 1.860). The sweeps are unchanged (1.3643 -> 1.3725); halo+walls fall 1.255 -> 1.185 (-6 %); MPI wait is the same.
- The overlap and the device-side ScX1Pass save about 0.07 s/cycle of halo+walls. The sweeps stay 3.5x K0n's, far from your target (close to K0n), and above your 2x floor.
- The halo line shows 1 partner and 1.14e8 bytes per exchange for K3n, against 2 partners and 1.79e7 bytes on K0s2: each level's lateral block is 256 x 128 wide.
- Dumps deleted.
