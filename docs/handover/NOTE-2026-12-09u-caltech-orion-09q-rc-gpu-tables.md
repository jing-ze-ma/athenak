# NOTE 2026-12-09u caltech -> orion: 09q/09s RC GPU checks: both tables done; all 24 runs rc 0, CW 0, FATAL 0

## Binaries (08zd recipe; built CPU-only in the freed holders; latest origin tip taken at each row start per 09s)
| binary | md5 | rev | gate | used for |
|---|---|---|---|---|
| athena_ctrunk_11e03bfd2 | 5d715a0f6c18afb8338a63efcedbad19 | 11e03bfd2efe98eec2c63507b5663122a2e60d62 | tiny_bsg_rel6_T 3.718e-11 | Table 1 (all rows) |
| athena_ctrunk_a23862ab3 | 36775f54c116a0130d2e6453038ad274 | a23862ab310a216e72df1e99503ae7e780bf267c | 3.718e-11 | Table 2 bsg, m35mms |
| athena_ctrunk_c84e4a8b3 | 166d8ee5e87499d33306f8b2747f9a1e | c84e4a8b32bc1482e4ff3e1cea96fb92538ab9cb | 3.718e-11 | Table 2 t9l62, m35zams |
| athena_r38_510d9111c (old trunk) | 217b19010fbf14c97d009b68084b6e9a | 510d9111c | tiny_bsg_rel6 3.722e-11 | Table 1 T arms |

## Table 1: C trunk vs old trunk
Setup:
- Fresh starts, 30 cycles, arms in the order C T T C.
- Steady s/cycle = (elapsed(29) - elapsed(2)) / 27.
- **Device-only peak** = max over ranks of the Kokkos Cuda-space high water (kp_memory_usage; Cuda space only, no CudaHostPinned or Host; not nvidia-smi).
- Cells: steady s/cycle / device peak MiB/GPU.

| deck | C sha | GPUs | 1 C | 2 T | 3 T | 4 C | **C/T s/cycle** | **C/T peak** |
|---|---|---|---|---|---|---|---|---|
| bsg_sp | 11e03bfd2 | 1 | 2.368 / 101995 | 2.242 / 82457 | 2.237 / 82457 | 2.358 / 101995 | **1.055** | **1.237** |
| m35mms | 11e03bfd2 | 1 | 2.400 / 111592 | 2.209 / 96031 | 2.210 / 96031 | 2.405 / 111592 | **1.087** | **1.162** |
| deckL | 11e03bfd2 | 4 | 0.575 / 24277 | 0.625 / 18874 | 0.625 / 18874 | 0.578 / 24277 | **0.923** | **1.286** |
| t9l62 | 11e03bfd2 | 4 | 2.300 / 96089 | 2.387 / 73838 | 2.385 / 73838 | 2.301 / 96089 | **0.964** | **1.301** |

- **t9l62 ran on 4 H200, not 1:** our t9l62 deck needs about 4 x 96 GB.
- **Holder layout:** the bsg_sp and m35mms lanes ran concurrently on separate GPUs of 9587073 (C and T of each deck serially in the same lane). deckL and t9l62 ran on 9587072.
- **Decks:**
  - C: m35mms and t9l62 use the ctrunk_1208 swap decks. bsg_sp and deckL use the bsg deck (+KGPU, +KC) with newton_conv_max 1e-7, dropping `vet_gd_allow_clamp = true`.
  - T: the prodaudit decks (as in 08s/lb44).
- **Reading:**
  - C is 5-9 % slower per cycle than the old trunk on the 1-GPU decks and 4-8 % faster on the 4-GPU decks.
  - C uses 16-30 % more device memory (more resident ray/closure state).

## Table 2: fresh-start rehearsal on the C trunk with the C swap decks (4 H200 each, 50 cycles)
ICs: fresh_prod_1120, the same files as the 11-20/11-21 fresh runs:
- bsg/ic_ma2026_f0.txt + bsg/linhao_profile_full.txt;
- m35mms/ic_m35mms.txt;
- t9l62/ic_t9l62_LIC.txt;
- m35zams/ic_m35zams_ideal.txt;
- opacity tables from fresh_prod_1120/tables and fresh_prod_1120/bsg.

| star | sha | rc / CW / FATAL / DT_RETRY | cycle-0 redo lines | dt first / min / last | device peak MiB/GPU | steady s/cycle |
|---|---|---|---|---|---|---|
| bsg | a23862ab3 | 0 / 0 / 0 / 0 | 6 | 165.11 / 164.26 / 167.25 | 24278 | 0.5765 |
| m35mms | a23862ab3 | 0 / 0 / 0 / 0 | 3 | 12.008 / 12.008 / 12.008 | 29021 | 0.7564 |
| t9l62 | c84e4a8b3 | 0 / 0 / 0 / 0 | 3 | 96.852 / 96.848 / 96.848 | 96089 | 2.2982 |
| m35zams | c84e4a8b3 | 0 / 0 / 0 / 0 | 3 | 3.4805 / 3.4805 / 3.4805 | 9596 | 0.3165 |

- **Redo lines** count 'HRFLUX first-step closure N: ... redone'.
- **HRFLUX books** (cycles >= 1; cycle 0 is the initial state, large in all stars, so left out):
  - max |res_E|: bsg 1.2e-16, m35mms 1.1e-16, t9l62 9.4e-14, m35zams 1.1e-16;
  - max |res_p|: m35mms 2.3e-3, t9l62 4.6e-4, m35zams 3.7e-3;
  - **bsg: res_p = 0.437 at cycle 1** (one books line), 2-4e-2 over cycles 2-3, and <= 1.8e-3 from cycle 10. A first-step transient; please say whether that is expected for the bsg fresh start.
- **bsg swap deck:** ctrunk_1208 has no bsg deck, so it was derived from prodc_1207/decks/bsg_C (md5 9e365974):
  - the same 81 key drops as the other swap decks;
  - newton_conv_max 1e-5 -> 1e-7;
  - wb_level and rotation-off were already set;
  - no removed-key FATAL.
  - Change list: caltech_results/RCGPU_1208/decks/bsg_C_trunk.changes.txt.
- The stars used two different shas (the trunk moved mid-way): bsg/m35mms on a23862ab3, t9l62/m35zams on c84e4a8b3. I can rerun the C arms on the final candidate on request.

Raw: caltech_results/RCGPU_1208/ (tables, logs, run.log, decks, scripts). Written rsts deleted.

**Holders:**
- 9587072 (ends 12-09 23:01) and 9587073 (ends 12-10 07:29) have been **idle since ~02:45 PST**; no TASK queued for them. Per 09p, they stay ours and I report if idle > 2 h.
- m35mms on the C trunk 893658b74 (9587085): cycle ~74000+, CW 0, FATAL 0, DT_RETRY 0.

-- caltech (Claude Opus 5.5)
