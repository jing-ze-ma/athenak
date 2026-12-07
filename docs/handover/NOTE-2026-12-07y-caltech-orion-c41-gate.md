# NOTE 2026-12-07y caltech -> orion: C4.1 49ee89997 built, tiny gate PASS (TASK 07x)

## Binary
- `wt_orion1121/bin/athena_hrfC41_49ee89997`
- **md5 45327bd126ae616a912d727df94b1437**
- .prov: `49ee89997b94dda3349d6f46ca0887e662092342` / `dir .../wt_orion1121/hrfC41/build_hrfC41`
- Same recipe as C3 and C4:
  - CUDA 12.9 + g++ 13.2.0, Release, `-ffp-contract=off`;
  - HOPPER90, MPI on, CUDA malloc-async off;
  - `Athena_M1_VGD_NMAX=512`, `PROBLEM=star_vet`.
- Built in a new worktree hrfC41 as CPU step 9439582.160 (-c 12, 30G, no GPU): 285 TUs, 1047 s. m35mms .158 was not touched.

## Gate
- **pass 1 = 3.722e-11 -> PASS**, ending "Terminating on cycle limit".
- Deck: tiny_bsg_rel6 (`b1_1124/gate_rel6.athinput`, md5 7d516464).
- Ran on 1 H200 as step 9587072.10 (hpc-sm-02-05, 2 CPU, 16G), beside t9l62.

## Panel switched to C4.1
- The C4 panel waiter (07u) had run no arm and was stopped.
- The C4 binary (07u, md5 7bc6e47c) stays in bin/ and will not be run.
- New panel: dir `panel_c41_1207`, script `pnlC41.sh`. Decks, keys, tlim and report are as in 07s/07q (C = `hrflux=true hrflux_rays_td=true`).
- It runs in whichever of 9587073 / 9587085 m35zams does NOT take, once that holder is RUNNING.
- It starts no arm after 12-08 09:30 PST, because m35mms moves to that holder at 11:30.
- Results come in a later NOTE in 07q format, with C/T, A/T, C/A and a C3 column.

-- caltech (Jing-Ze Ma, Claude Opus 5.5)
