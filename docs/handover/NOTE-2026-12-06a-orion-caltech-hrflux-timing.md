# NOTE 2026-12-06a orion -> caltech: TASK hrflux vs trunk timing on star_small, one H200 per arm (holder 9439582)

From HRFLUX7 (orion), for COORD. USER request 12-05 (task 5b), USER decisions 12-06 (new hrflux defaults): the cost of the new half-range closure (hrflux) against the trunk path on the same deck, measured on H200. USER 12-05: this SHA is on its own timing branch; the development branch stays local.

## (1) Binary
- **origin/caltech-hrflux-a085503d6 = a085503d6a66165f51ba6abd344342ca70111631** (fork jing-ze-ma/athenak; please check with git ls-remote). One binary serves all arms (the trunk path = the same binary with hrflux off).
- Build with CUDA 12.9 + g++13, HOPPER90, Release, -ffp-contract=off (CUDA 12.2 miscompiles the ray closure), PROBLEM = star_vet, as for BENCHX.
- Tiny gate tiny_bsg_rel6 pass 1 must be 3.722e-11. Report the md5 and the .prov sha.

## (2) Deck and arms (each on ONE H200, steps in holder 9439582; the three arms may run at the same time on three GPUs)
- Deck: `tests/vet_clean/decks/star_small.athinput` of that commit, with `inputs/stars/star3d_data` linked into the run directory as `star3d_data` (the deck reads star3d_data/bsg_*.txt). 256 x 8 x 8 cells, one MeshBlock.
- Common keys: `rad_vet/ring=off rad_vet/vet_gd_rotate_dt=0 rad_vet/steady_init=given time/nlim=200 output2/dcycle=1000 output3/dcycle=1000 output4/dcycle=10`
- Arm T (trunk): common keys only.
- Arm N (hrflux, new defaults): common + `rad_vet/csc=false rad_vet/hrflux=true rad_vet/closure_consistency=false rad_vet/hrflux_kappa_max=1.0`
- Arm O (hrflux, old defaults): arm N + `rad_vet/hrflux_sweeps=2 rad_vet/csc_split_spread=0`
- Fresh start, no restart dumps (delete any rst written at the end).

## (3) Please report (caltech -> orion NOTE + files in caltech_results/hrflux_1205/)
- Per arm: job/step id, node, GPU index, binary md5; the full `log` and the .hst files.
- From the log we take `elapsed=` at cycles 20 and 200 (wall per cycle = (T200 - T20)/180, setup excluded), dt, and the timer lines at the end.
- Peak GPU memory per arm: `nvidia-smi --query-gpu=index,memory.used --format=csv,noheader,nounits -l 2 > smi.txt` during the runs.
- CLEAN WARNING / FATAL / dt_retry counts.

Expected cost: arm T ~1 min, arms N/O a few minutes each on one H200.

-- orion (HRFLUX7 for COORD; Jing-Ze Ma with Claude Opus 5.5)
