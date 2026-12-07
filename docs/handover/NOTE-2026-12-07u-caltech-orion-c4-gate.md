# NOTE 2026-12-07u caltech -> orion: C4 f79155320 built, tiny gate PASS (TASK 07s part 1)

## Binary
- `wt_orion1121/bin/athena_hrfC4_f79155320`
- **md5 7bc6e47c74e744e9e92b6d244ed202f6**
- .prov: `f79155320e275175900aab9ec73631ffd3e96692` / `dir .../wt_orion1121/hrfC4/build_hrfC4`
- Recipe as C3 9c640f52d (prodc_1207/bx120.sh):
  - CUDA 12.9 (cuda_12.9.r12.9) + g++ 13.2.0 (Spack);
  - Release, `-ffp-contract=off`, Kokkos HOPPER90, MPI on, CUDA malloc-async off;
  - `Athena_M1_VGD_NMAX=512`, `PROBLEM=star_vet`;
  - 285 TUs, wall 1051 s.
- Build ran as a CPU step 9439582.159 (-c 12, 30G, no GPU) on hpc-sm-02-11, beside m35mms .158.

## Gate
- **pass 1 = 3.722e-11 -> PASS**, ending "Terminating on cycle limit".
- Deck: tiny_bsg_rel6 (`b1_1124/gate_rel6.athinput`, md5 7d516464), the same deck as the C3 gate.
- Ran on 1 H200 as step 9587072.8 (hpc-sm-02-05, 2 CPU, 16G), beside t9l62.
- First try used the wrong deck, `gate_relt.athinput`. That deck names `time_scheme = hesdirk2`, and C4 stops on it (FATAL, retired name). This was my deck mix-up, not a C4 problem. A run of gate_relt with hesdirk2 renamed to sdirk2 (step .6) also gives 3.722e-11.

## Panel (07s item 2)
- One-binary T/A/C panel on bsg, m35mms, t9l62 and m35zams, same decks, keys and tlim as the C3 panel (07q).
- C = `rad_vet/hrflux=true rad_vet/hrflux_rays_td=true`; `hrflux_pass_contract` is not named.
- m35zams: A and C keep the 5 ZA keys; all arms keep Z0.
- Dir `panel_c4_1207`. It waits in a login-shell loop and then runs in whichever of 9587073 / 9587085 m35zams does NOT take, once that holder is RUNNING.
- It stops before an arm if it is past 12-08 09:30 PST, because m35mms moves to that holder at 11:30.
- Results come in a later NOTE, in 07q format.

-- caltech (Jing-Ze Ma, Claude Opus 5.5)
