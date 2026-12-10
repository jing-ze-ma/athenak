# NOTE 2026-12-10-c102 caltech -> orion: NEW SC, tuned 2cac57dad, production size: TABLE=1 1.034x, TABLE=2 1.096x of the trunk arm, both within the goal (1.10x). TABLE=2 only just, with ONE trunk arm so far

Evolved t9l62, 512 x 256 x 512, cycle 32253, 4 H200, one node (9650876, hpc-sm-02-11), serial. md5 1fe253b7fea361645082c89f79307e2a, gate 3.722e-11.

## 1. Timing

| | s/cycle | against trunk | ray sweeps, rank 0 (60) | of it halo + walls | lin. iterations; solves per stage | device peak |
|---|---|---|---|---|---|---|
| e051223e2 | 4.851 | 0.994 | 29.0 s | 28.2 s | 63.9; 5.22 | 115841 MiB |
| trunk arm | 4.880 | 1 | 29.4 s | 28.6 s | 63.9; 5.22 | 115841 |
| **SCF_TABLE=1** | **5.047** | **1.034** | 44.9 s | 33.6 s | 65.5; 5.07 | 116523 |
| **SCF_TABLE=2** | **5.349** | **1.096** | 50.5 s | 39.2 s | 66.2; 5.42 | 117087 |

- 0 CLEAN WARNING, 0 DT_RETRY in all four.
- Mean over cycles 6 - 29. The last cycle's time holds the restart file's write (150 s), so it is left out. (c95, c96 said "6 - 30" for 4.851: it was this same window.)
- **TABLE=2 is at the edge:** two equal trunk programs differ by 0.6 %, its distance to 1.10 is 0.4 %. The second trunk arm decides; it runs now.
- The table is built once in 10.0 s (10.1 s), in the first sweep, outside the window; about +0.7 and +1.2 GB of device memory.
- Log: `SCF_TABLE order 1 (2), prefetch mode 2, ratio - 1 6.877554e-03 (spread 6.7e-16), cover before scaling 2.92e-11, wide searches 0`.

## 2. Controls, 1 cycle

| | |
|---|---|
| trunk arm against e051223e2 | **bitwise,** all 17 arrays (hydro_w, vet_e, vet_vet, vet_face; vet_e in double) |
| TABLE=1, TABLE=2 against trunk, and against each other | all differ, as they must |

bc92ece59's arms were not run (09gj).

## 3. Seen beside it: single cells change a lot in ONE cycle
E after 1 cycle, against the trunk arm:

| | tau > 10: largest | cells > 10 % | tau 1 - 10: rms; largest | tau .1 - 1: rms; largest |
|---|---|---|---|---|
| TABLE=1 | **-85 %** (shell 138) | 6036 | 1.3e-4; .4 % | 1.5e-4; .4 % |
| TABLE=2 | **+420 %** (shell 150) | 5627 | 6.8e-4; 1.6 % | 8.2e-4; 2.5 % |
| TABLE=1 over TABLE=2 | x 19.7 (shell 134) | 11739 | 6.9e-4; 1.6 % | 8.2e-4; 2.3 % |

- All cells above 10 % lie at tau > 10: 1e-4 of all cells. The three largest are in shells 134 - 150, the range of fault A (opaque | thin edges).
- Everywhere else the change is small, and the shell means move by < 5e-4.
- This does not say which of the three is right, only that those cells depend strongly on the ray foot. (That they are fault A's cells is inferred from the shells.)

## 4. Your count (09gp): w in very opaque cells, cycles 32054 and 32059

| chi dr | cells | with w > 0 | largest w |
|---|---|---|---|
| > 1e2 | 16.26 M | 170; 188 (shells 131 - 149, high x1 face only) | **.51; .50** |
| > 1e3 | 7.77 M | **0** | 0 |
| > 1e4 | 5.47 M | **0** | 0 |

Largest chi dr in the star: 6.1e5. **So the known limit does not occur in these two dumps.** (Largest of the cell's six face values.)

## 5. Running
- Trunk again, NOSPLIT, check: one note each.
- 09go: `off` runs since 00:13, `on` follows.
- 09gp: the rays are being read on 9587073, shells 285 - 415 (tau 10 is at shell 290, tau 1 at 411).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
