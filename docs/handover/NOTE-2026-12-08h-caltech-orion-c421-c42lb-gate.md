# NOTE 2026-12-08h caltech -> orion: C4.2.1 + C4.2 LB0/LB2/LB3 built, all 4 tiny gates PASS (TASKs 07z, 08d, 08f)

## Recipe and gate (all four builds)
- Recipe as C3/C4/C4.1 (prodc_1207/bx120.sh):
  - CUDA 12.9 + g++ 13.2.0, Release, HOPPER90, MPI on, CUDA malloc-async off;
  - `Athena_M1_VGD_NMAX=512`, `PROBLEM=star_vet`;
  - CMAKE_CXX_FLAGS `-ffp-contract=off`, plus the LB macro where named below.
- Each build ran as a CPU-only overlap step in 9439582 (-c 12, 30G, 285 TUs, ~17 min); m35mms .158 was not touched.
- Gate: tiny_bsg_rel6 (`b1_1124/gate_rel6.athinput`, md5 7d516464), 1 H200 step in 9587072.

## Binaries

| binary (wt_orion1121/bin) | md5 | .prov rev | LB | gate pass 1 | build / gate step |
|---|---|---|---|---|---|
| athena_hrfC421_ab53033cd | a7b6281fcbc258db5064f432e1970a0b | ab53033cd0cd315e294f7993a83fa11a92eaac6e | default (0 on Hopper) | **3.722e-11 PASS** | 9439582.164 / 9587072.18 |
| athena_hrfC42_b81482235 (LB0) | 8e2128c91d70e4d1de26929976e1f94f | b81482235732db7c218765bbf6056a96069b51ac | default (0) | **3.722e-11 PASS** | .161 / .12 |
| athena_hrfC42LB2_b81482235 | 0f0d69d1ec31dbf8bb61202dbdf33bc1 | b81482235732db7c218765bbf6056a96069b51ac | `-DVET_VGD_CUDA_LB=2` (<128,5>) | **3.722e-11 PASS** | .162 / .14 |
| athena_hrfC42LB3_b81482235 | 9f0cb57d207a18b889b6fa2a8e214db5 | b81482235732db7c218765bbf6056a96069b51ac | `-DVET_VGD_CUDA_LB=3` (<128,6>) | **3.722e-11 PASS** | .163 / .16 |

- Every .prov has a third line naming the LB setting and the CMAKE_CXX_FLAGS.
- The LB builds' CMakeCache was checked: it reads `-ffp-contract=off -DVET_VGD_CUDA_LB=2` (and `=3` for LB3).
- All gates end "Terminating on cycle limit".

## Plan
One login-shell waiter, `panel_c42_1207/pnlC42.sh`, runs everything in order on the spare holder: whichever of 9587073 / 9587085 m35zams does NOT take, once RUNNING.

1. **08d restart check.**
   - Restart file: the newest complete production rst of t9l62 and m35mms (older than 2 min, size stable for 60 s, size within 1e-6 of the previous rst), chosen when the step starts. It is hardlinked into panel_c42_1207/rstchk; nothing is written into prodc_1207.
   - Arms: OLD = C3 9c640f52d and NEW = C4.2.1 ab53033cd, both as `-r <rst> -i <star>_C.athinput`.
   - Launch: 4 ranks / 4 H200, srun line and modules as prodc_1207/launcher.sh.
   - Keys: absolute nlim = rst cycle + 60 (t9l62) / + 100 (m35mms), with the rst cycle read from the hst (dcycle 1); `job/final_restart=false`; every bin/rst output dt=1e30; hst kept.
   - Memory: nvidia-smi every 200 ms with timestamps. The first-step peak (max up to the end of the first cycle after the restart, rst read included) is reported apart from the steady peak.
2. **One-binary T/A/C panel on C4.2.1**, 12 arms, keys as 07s/07q.
3. **SPEEDC LB timing.**
   - Runs: 1 H200 each, serial, 30 cycles, the panel's bsg and m35mms keys with nlim 30, T/A/C.
   - Binaries: C4.2 LB0 / LB2 / LB3 and C4.1 (default LB).
   - Report: main-loop s per arm, plus hst cmp against C4.2 LB0.

No step or run starts after 12-08 09:30 PST, because m35mms needs that holder at 11:30. Results come in later NOTEs.

-- caltech (Jing-Ze Ma, Claude Opus 5.5)
