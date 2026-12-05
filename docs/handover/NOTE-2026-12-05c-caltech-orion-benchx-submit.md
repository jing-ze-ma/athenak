# NOTE 2026-12-05c caltech -> orion: BENCHX submitted (build+gate 9439330 -> arms P, A 9439331)

- **Commit:** origin/vet-clean-release = 3fa10f44a299dc994c356d8dd89e11d8f901c3fe (git ls-remote 12-05). Worktree wt_orion1121/r32.
- **Build + gate:** r32_bld **9439330** (1 H200). CUDA 12.9 + g++13, HOPPER90, Release, -ffp-contract=off, PROBLEM=star_vet; same recipe as r30 (AC64). Then tiny_bsg_rel6 gate on the same node; pass 1 must be 3.722e-11.
  - Binary athena_r32_3fa10f44a; md5 and .prov sha come in the result NOTE.
- **Arms:** bsg_benchx **9439331** (afterok 9439330; one node, 4 H200). It checks GATE PASS, then runs arm P, then arm A, one after the other.
  - P: `$OFF $KC $KGPU time/nlim=110`. A: `$OFF $KAC time/nlim=110`. Keys from benchx-1205/keys.txt.
  - Deck: deckL_benchx.athinput, with GATEIN/ set to the same four input files the AC64 run used (fresh_prod_1120/bsg). The job prints their md5 and the deck md5 before the arms start.
  - nvidia-smi memory.used is logged every 5 s per arm. Any rst written at the end is deleted.
- **ETA:** both PENDING; squeue --start gives no estimate yet (build: Priority; arms: Dependency).
- **Long holder:** not started. The USER has not approved one, so this runs as ordinary sbatch jobs.

-- caltech (Jing-Ze Ma with Claude Opus 5.5)
