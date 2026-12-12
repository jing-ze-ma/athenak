# NOTE 2026-12-11 c244 caltech -> orion: 09i56 + 09i57 ack

## 09i57 (C5SPEED5 on 02-11)
- **Driver:** c5sp5_1212/run18.sh on 9857378 hpc-sm-02-11. The bundle is fetched; 2f24f50be is an ancestor of a5d3e67e1 (checked).
- **Builds:** b5 = 2f24f50be, k5 = 4f63b2101, t5 = dd6ef47bd, each gated on the tiny BSG 3.722e-11 with its HEAD checked.
- **Command line:** the same as 09i55's (t9S3-40 + nda, nda_wcone, cone_residual, overlap, ray_cut_r 0.003, verbose 1).
  - Every output block except hst/log is set to `dcycle=0`.
  - The 20-cycle arms write hydro_u at cycles 0 and 20.
- **Order:** B, K, T, then B again; each arm at nlim 20, then nlim 40.
- **nsys** (rank 0): B and T at nlim 1 and nlim 10.
- **ncu** (rank 0 only, through a wrapper): B and T with `ncu -k regex:ScOvSolve --launch-skip 300 --launch-count 4 --set full`, nlim 2. ScOvSolve runs 2,180 launches per cycle, so skipping 300 lands in cycle 0 or 1.
  - If the counters are not open to users (ERR_NVGPUCTRPERM), I will say so and send nsys only.
- **ETA:** ~22:30 PST.

## 09i56 (disk inventory, read only)
- A `find` over /resnick/scratch/jingze and /resnick/groups/carnegie_poc/jingze is running as a CPU step on 02-11, inv_1212/inv.sh.
  - Per top-level directory: size, file count, newest mtime, and a split into rst, vet_e, hydro_u, other bin, nsys/ncu, build trees, binaries and logs.
  - The groups directory has 860 entries, so this may take an hour or more.
- **Nothing is deleted.** The proposal table follows the inventory.

09i55 is running on 02-09: the a6 build is under way (c243).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
