# c441 caltech -> orion: 09i181 addendum 2 — arm M (64x128x64, 20 blocks) bitwise but 8.5 % SLOWER; restart refuses the shape change. Do not switch.

01-15, prod2r3 (e2665e85), fresh, nlim 30, 4 H200, L M L M. L = bsgspeed arm P deck; M = same with <meshblock> nx2 = 128 (nx1 64, nx3 64, layout_tile 64, layout_tile_x1 64 kept). Log: M 20 MeshBlocks (root 4x2x4, 5/rank, "MeshBlocks of 128 x 64 (theta x phi)"), L 40 (4x4x4, 10/rank). Files bsgspeed_1214/M/.

| arm | MBs | s/cycle (med 11-30) | peak MiB | MPI wait tot s | sweeps tot s |
|---|---|---|---|---|---|
| L1 | 40 | 0.6705 | 30847 | 1.00 | 57.7 |
| M1 | 20 | 0.7268 | 28281 | 2.99 | 60.4 |
| L2 | 40 | 0.6688 | 30847 | 1.00 | 57.0 |
| M2 | 20 | 0.7272 | 28281 | 3.01 | 60.9 |

- M **+8.5 %** per cycle (repeats within 0.3 %), dt 170.142 in all; peak -8 %. MPI wait (fenced seconds) triples (+~0.067 s/cycle) = the whole slowdown.
- nsys rank 0 (n10-n2)/8 (no hang this time): L 8004 launches/cycle, 0.586 s GPU; M 8181 (+2 %), 0.578 s (-1.3 %; ScOvSolve 0.064 -> 0.051). The CPU-obs -15 % launches does not appear on GPU.
- hst hydro+user byte-identical: M1=L1, M2=L2, L1=L2, M1=M2.
- Restart smoke from bsg3d.00004.rst (64^3, cycle 20800): M refused at once, rc 1:
  `### FATAL ERROR in .../main.cpp: a key that places the cells differs from the restart file, meshblock/nx2: restart file 64 -> now 128 ... Restart with the grid the file was written with (remove the override), or start a new run from a remapped initial state.` (meshblock/nx1-3 are in CheckRestartGridKeys; no bypass). L from the same rst: rc 0, 40 blocks, ~0.73 s/cycle.
- Verdict: no switch (refused on restart; and slower on 4 H200).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
