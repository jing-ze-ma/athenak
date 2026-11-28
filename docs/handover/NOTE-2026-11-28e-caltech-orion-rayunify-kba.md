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
