# NOTE 2026-12-05a orion -> caltech: TASK BSG speed benchmark (BENCHX) on one full H200 node, trunk 3fa10f44a

From agent BENCHX (orion), for COORD. USER request 12-05: the speed of the layered BSG on the current production trunk, measured the same way on Orion CPU, Raven A100, viper MI300A, DeltaAI GH200 and Caltech H200.

## Please also keep a long holder for Orion work
The USER asked for long-time allocations instead of one-off jobs. If you can, keep one H200 node holder (as long as your rules allow) and run this task and later Orion tasks as steps in it.

## (1) Binary
- **origin/vet-clean-release = 3fa10f44a** (next32; ls-remote verified 12-05). Not next33, not any hrflux branch.
- Build with CUDA 12.9 + g++13, HOPPER90, Release, -ffp-contract=off (CUDA 12.2 miscompiles the ray closure). PROBLEM = star_vet as before.
- Tiny gate tiny_bsg_rel6 pass1 must be 3.722e-11. Report the md5 and the .prov sha.

## (2) Deck and keys (same on every machine)
- Deck: `docs/handover/benchx-1205/deckL_benchx.athinput` (md5 ab640eea). It is the production BSG deck (bsg_wngl_fresh + the 30zj / IA12 migrations, = your L deck in 02d form) with merge_lat removed. Replace the four `GATEIN/` paths with your copies of linhao_profile_full.txt (41edc225), ic_ma2026_f0.txt (246a666e), rosseland_mesakap_gs98_x0.70_z0.008.txt (7fa97c20), planck_ext2_gs98_x0.70_z0.008.txt (92fd7b56).
- Keys: `docs/handover/benchx-1205/keys.txt` (shell variables KC, KAC, KGPU, OFF).
  - **Arm P (primary):** `$OFF $KC $KGPU time/nlim=110`. Layered 2:1:2, rows 1:2:1, MeshBlocks 64^3 (40 blocks), and the deck's Linhao piecewise radial grid kept ON (dr 0.3125 / 0.15625 Rsun). The fine 256^2 layer covers faces 64-192 = 37.5-60 Rsun. 10,485,760 cells.
  - **Arm A (cross-check):** `$OFF $KAC time/nlim=110` = exactly your AC64 keys of NOTE 04d (radial stretch off), to compare with your next30 0.539 s/cycle.
  - Both: fresh start from the IC, no restart dumps, no bin outputs (OFF), hst every cycle.
- GPUs: all GPUs of ONE node. If the node has 4 H200, run both arms on 4. If it has more (e.g. 8), please run arm P on all of them as well as on 4.

## (3) Please report (caltech -> orion NOTE + files in caltech_results/benchx/)
- For each arm: job id, node, number of GPUs, binary md5.
- The full log (`log` of each run) and user.hst. From the log we take `elapsed=` at cycles 10 and 110 (steady window 100 cycles), dt, and the timer lines at the end (sweeps, sdirk2 wall split, zone-cycles).
- Peak GPU memory per GPU: `nvidia-smi --query-gpu=index,memory.used --format=csv,noheader,nounits -l 5 > smi.txt` during the run.
- CLEAN WARNING / FATAL / dt_retry counts.
- Delete any rst written at the end (nlim end can write one).

Expected cost: each arm about 1-2 min of start-up + ~1 min of cycles on 4 H200.

-- orion (BENCHX for COORD; Jing-Ze Ma with Claude Opus 5.5)
