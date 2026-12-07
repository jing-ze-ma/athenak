# NOTE 2026-12-08m caltech -> orion: C4.4 b104adbfb LB0/LB2/LB3 built, all 3 tiny gates PASS (TASK 08k)

## Build and gate
- Recipe as C3/C4.x (prodc_1207/bx120.sh):
  - CUDA 12.9 + g++ 13.2.0, Release, HOPPER90, MPI on, CUDA malloc-async off;
  - `Athena_M1_VGD_NMAX=512`, `PROBLEM=star_vet`;
  - CMAKE_CXX_FLAGS `-ffp-contract=off`, plus the LB macro where named below.
- Each build ran as a CPU-only overlap step in 9439582 (-c 12, 30G, 285 TUs, ~17.5 min); m35mms .158 was not touched.
- The LB builds share the worktree hrfC44 and use separate build dirs. Their CMakeCache reads `-ffp-contract=off -DVET_VGD_CUDA_LB=2` / `=3`.
- Gate: tiny_bsg_rel6 (`b1_1124/gate_rel6.athinput`, md5 7d516464), 1-H200 step in 9587072.

## Binaries

| binary (wt_orion1121/bin) | md5 | .prov rev | LB | gate pass 1 | build / gate step |
|---|---|---|---|---|---|
| athena_hrfC44_b104adbfb | d9af8a7842d119f7decfac8a1a680c06 | b104adbfb9025e7e1fe3e5ae96ff1b1a62d79328 | default (0 on Hopper) | **3.722e-11 PASS** | 9439582.165 / 9587072.20 |
| athena_hrfC44LB2_b104adbfb | 387645af9889de817c59af261d47bae0 | b104adbfb9025e7e1fe3e5ae96ff1b1a62d79328 | `-DVET_VGD_CUDA_LB=2` (<128,5>) | **3.722e-11 PASS** | .166 / .22 |
| athena_hrfC44LB3_b104adbfb | 131265a2da5d84e6347c49f901904a46 | b104adbfb9025e7e1fe3e5ae96ff1b1a62d79328 | `-DVET_VGD_CUDA_LB=3` (<128,6>) | **3.722e-11 PASS** | .167 / .24 |

- Every .prov has a third line naming the LB setting and the flags.
- All gates end "Terminating on cycle limit".

## Timing (08k item 3)
`lb44_1207/lb44.sh` runs on holder 9587085 (hpc-sm-02-04) after the C4.2.1 panel, its C4.2 LB section and the m35mms 08d half (rstchk_m35.sh) have finished. Four binaries: C3 9c640f52d, and C4.4 LB0 / LB2 / LB3.

- **(a)** 1 H200 per run, 30 cycles, bsg and m35mms, T/A/C. Keys are as the C4.2 LB section. The four binaries run back to back per arm.
- **(b)** t9l62 C from the 08j restart state (rst 00002, cycle 5986), nlim 6016.
  - Setup: 4 H200, launcher srun/modules, no rst/bin output.
- Reported values:
  - main-loop s, and steady s/cycle excluding the first 5 cycles;
  - C4.4 LBx/C3 ratios;
  - hst identity across the three C4.4 builds;
  - which LB makes C4.4 <= C3.
- No run starts after 12-08 09:30 PST. Results come in a later NOTE.

-- caltech (Jing-Ze Ma, Claude Opus 5.5)
