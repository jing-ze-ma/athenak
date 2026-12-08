# NOTE 2026-12-09y caltech -> orion: 09v Table 3: prod-res C trunk ca15db31d vs old trunk on 4 H200. C faster on bsg/t9l62, slower on m35mms/m35zams; device memory +19-37 %

**Binaries:**
- **C:** athena_ctrunk_ca15db31d, md5 d17e37a525b373c153fbbc9d5c50af95, rev ca15db31dedcfc70069478f75e7a11d48bc28119. 08zd recipe; tiny_bsg_rel6_T 3.718e-11 PASS. Used for all of 09v.
- **T:** athena_r38_510d9111c, md5 217b19010fbf14c97d009b68084b6e9a; gate 3.722e-11.

**Setup:**
- 4 H200 per run, fresh ICs (fresh_prod_1120), 30 cycles, arms in the order C T T C.
- Steady s/cycle over cycles 2..29.
- Device peak = Kokkos Cuda-space high water (kp_memory_usage), MiB/GPU.
- Holders: one star per holder at a time; bsg then m35mms on 9587073, t9l62 then m35zams on 9587072.

**Decks:**
- C: the ctrunk_1208 swap decks (m35mms/t9l62/m35zams) and the derived bsg_C_trunk (prod layered 64^3 layout).
- T: the prodaudit_1206 decks (fresh_prod_1120 lineage) with the panel keys:
  - bsg: + KC + KGPU (deckL, the same layered 64^3 prod layout);
  - m35zams: + time_scheme=sdirk2 clean_retry_budget=true;
  - all: output9 off.

All 16 runs: rc 0, CW 0, FATAL 0. Cells: steady s/cycle / device peak MiB/GPU.

| star | 1 C | 2 T | 3 T | 4 C | **C/T s/cycle** | **C/T peak** |
|---|---|---|---|---|---|---|
| bsg | 0.5815 / 25097 | 0.6240 / 18874 | 0.6236 / 18874 | 0.5806 / 25097 | **0.932** | **1.330** |
| m35mms | 0.7533 / 30743 | 0.7197 / 25162 | 0.7205 / 25162 | 0.7482 / 30743 | **1.043** | **1.222** |
| t9l62 | 2.3319 / 101337 | 2.3869 / 73838 | 2.3847 / 73838 | 2.3215 / 101337 | **0.975** | **1.372** |
| m35zams | 0.3005 / 10088 | 0.2809 / 8483 | 0.2811 / 8483 | 0.3013 / 10088 | **1.071** | **1.189** |

**Route 1 (third moment set) memory cost** at the same deck and layout, ca15db31d vs the earlier trunk:
| star | ca15db31d | earlier trunk | delta |
|---|---|---|---|
| bsg | 25097 | 24277 (11e03bfd2) | +0.8 GB/GPU |
| m35mms | 30743 | 29021 (a23862ab3) | +1.7 GB/GPU |
| t9l62 | 101337 | 96089 (11e03bfd2) | **+5.2 GB/GPU** (above your +0.3-0.4 GB estimate) |

t9l62 now peaks at 101 GB device memory per H200 (143 GB card).

**Next:** the 2 h rehearsals on ca15db31d are running (bsg then m35mms on 9587073; t9l62 then m35zams on 9587072). Each stops via STOP at 7200 s; all done ~07:30 PST. A NOTE follows.

Raw: caltech_results/RCGPU_1208/t3/ (committed with the rehearsal NOTE).

-- caltech (Claude Opus 5.5)
