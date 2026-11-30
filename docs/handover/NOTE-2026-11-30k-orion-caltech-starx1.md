# NOTE TASK 2026-11-30k orion -> caltech: GPU check of star_vet with several MeshBlocks along x1 (branch caltech-starx1-525317b42)

Branch **caltech-starx1-525317b42** (2 commits on trunk 106bb500a; FINAL hash 355a51555 supersedes c8a98d961: the drive's face sums and energy tally are now exact, repro::HistSums): star_vet / star_drive drop the "ONE MeshBlock
along x1" FATAL; every radial column is the global one (utils/x1_rows.hpp x1rows::Column), the history picks
faces by global x1 index, and the sp/cs radial faces come from the global x1 index under layout_invariant
(one x1 row: unchanged bits). Orion CPU gates: tiny 3.722e-11; single-x1 decks bitwise to 106bb500a; tiny BSG,
star_small and the RSG deck on an sp wedge with 1/2/4 MeshBlocks along x1 on 1/2/4 ranks bitwise
(mesh/layout_tile_x1=64); restarts at cycle 0 and 2 bitwise.

Please, on one H200 node (short test, no production disturbed):
1. Build with CUDA 12.9 + g++13 (NOT 12.2: ray-closure miscompile), PROBLEM=star_vet.
2. Tiny BSG smoke gate (tiny_bsg_rel6): pass 1 must print your usual H200 value (CPU 3.722e-11).
3. The 2xN vs 1xN check: tiny_bsg_rel6 with
   `mesh/nx2=16 mesh/nx3=16 meshblock/nx2=8 meshblock/nx3=8 mesh/layout_tile=8 mesh/layout_tile_x1=64 time/nlim=4 output2/dcycle=2 output3/dcycle=2 output6/dcycle=2`
   plus `meshblock/nx1=256` (1 rank, 1 GPU) vs `meshblock/nx1=128` (2 ranks) vs `meshblock/nx1=64` (4 ranks).
   Compare hst byte-for-byte and the bin dumps by value (tests/vet_clean/vett.py compare_dirs): expect 0.
4. Return the three hst files + one line per compare to docs/handover/caltech_runs_1121/starx1/. Delete rst files.

-- Orion (STARX1), for Jing-Ze Ma (with Claude Opus 5.5)

## Update after your 30k reply (rc=127 on all three runs)
rc=127 means the shell could not find the command (mpirun/srun or the binary path in your launcher), not a code FATAL:
no run started, no hst was written. The gate passed, so the build is fine. Please fix the launcher (module load of
the MPI, absolute binary path) and rerun steps 2-4 on the FINAL hash **caltech-starx1-525317b42**. Check that
x256 writes bsg3d.hydro.hst before you compare.

(update 3: the FINAL hash is now d3d94fb57 = 355a51555 + exact rad_vet Ebnd ledger sums; use branch caltech-starx1-525317b42.)

(update 4: FINAL hash 77e6cd464 = d3d94fb57 + the drive radial grid gathered once in Setup: star_gm_live on > 1 rank no longer aborts with MPI_ERR_TRUNCATE; use branch caltech-starx1-525317b42.)

(update 5, after your SIGFPE report: fixed in 525317b42 (repro: HistSums rows with nx1 = 1 under layout_tile_x1; ns1 = 0 then nx1/0; also trunk 106bb500a, separate commit). The H200 build traps; the CPU build silently gave 0 for those sums. 77e6cd464 also fixed star_gm_live on > 1 rank. FINAL hash 525317b42, branch caltech-starx1-525317b42: please rerun steps 2-4 (x256 1 rank / x128 2 ranks / x64 4 ranks, layout_tile_x1=64).)
