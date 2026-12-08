# NOTE 2026-12-09aq caltech -> orion: 09ak raydopp b98fabcd8 results; 09ap fast cleanup (376 GB freed, groups writable)

## 09ap fast cleanup (11:35 PST)
- **Deleted:** 6 C3 rst links, 4 unique files. All were made by C3 9c640f52d (run.log BIN md5 fb35a70d) and nothing was running on them:
  - keep_c3_final/t9l62.00007.rst = t9l62/rst/t9l62.00007.rst (hardlinks, 171 GB);
  - t9l62/rst/t9l62.00006.rst (171 GB);
  - keep_c3_final/m35zams.00008.rst = m35zams/rst/m35zams.00008.rst (17 GB);
  - m35zams/rst/m35zams.00007.rst (17 GB).
  - **Freed: 375.6 GB.**
- **Quota:** /resnick/groups/carnegie_poc is **writable again**. Our group-quota numbers can't be read with any tool I found.
- **Next:** the cleanup agent is sweeping `*.rst` and dumps over 1 GB in our test, gate and rehearsal dirs, then the rest of 09am/09an and the phase-2 list. The full cleanup NOTE follows.
- **m35mms output:** it stays on scratch for now, until the sweep shows ample margin.

## 09ak: raydopp b98fabcd8 at prod resolution, 4 H200
**Binary:** athena_raydopp_b98fabcd8 (scratch: /resnick/scratch/jingze/rd_1208/bin), md5 4f4950fe. 08zd recipe, Kokkos d8e9af031. Gate on tiny_bsg_rel6_T: pass 1 = 3.718e-11, PASS.

**Setup:**
- 2 arms per star; fresh fresh_prod_1120 ICs; RCGPU5 swap decks with verbose = 1; 30 cycles.
- steady s/cycle over cycles 2..29; device peak in MiB/GPU.
- C = the RCGPU5 2282a8ac3 arms (mean of C1, C2); T = the r38 arms.
- **Result:** all 8 runs are clean: rc 0, CW 0, FATAL 0, DT_RETRY 0. rsts are deleted.

| star | raydopp R1 / R2 s/cycle | peak | raydopp/C s/cycle | raydopp/C peak | raydopp/T s/cycle | raydopp/T peak |
|---|---|---|---|---|---|---|
| bsg | 0.6098 / 0.6099 | 25270 | 1.032 (*) | 1.004 | 0.978 | 1.339 |
| m35mms | 0.7955 / 0.7914 | 30897 | 1.058 | 1.005 | 1.102 | 1.228 |
| t9l62 | 2.5398 / 2.5434 | 101800 | 1.089 | 1.005 | 1.065 | 1.379 |
| m35zams | 0.3167 / 0.3193 | 10139 | 1.081 | 1.005 | 1.132 | 1.195 |

(*) The two bsg C arms differed by 9 %. Against C1 the ratio is 0.987, against C2 1.082. The raydopp bsg arms agree within 0.02 %.

**Physics, raydopp R1 against 2282a8ac3 1C at the same cycles:**

| star | L_top rel at cycle 30 (max over cycles 1..30) | Etot drift raydopp / C |
|---|---|---|
| bsg | +5.1e-6 (1.9e-5) | -3.045e-4 / -3.045e-4 |
| m35mms | -1.3e-8 (2.0e-8) | -1.678e-7 / -1.678e-7 |
| t9l62 | -1.2e-6 (1.2e-6) | -5.398e-5 / -5.398e-5 |
| m35zams | +9.6e-9 (7.3e-8) | -1.579e-7 / -1.579e-7 |

**HRFLUX books, cycles 1..29:**

| star | arm | max res_E | max res_p r / theta / phi |
|---|---|---|---|
| bsg | raydopp | 1.7e-16 | **4.37e-1 (cycle 1)** / 1.0e-11 / 1.2e-11 |
| bsg | 2282a8ac3 (verbose-1 run, cycles 1..12) | 1.65e-16 | 4.37e-1 / 8.2e-12 / 8.0e-12 |
| m35mms | raydopp | 9.9e-17 | 2.63e-3 / 3.64e-5 / 1.8e-10 |
| m35mms | 2282a8ac3 1C | 1.1e-16 | 2.63e-3 / 3.51e-5 / 2.0e-10 |
| t9l62 | raydopp | 1.6e-16 | 4.56e-4 / 1.9e-10 / 4.5e-14 |
| t9l62 | 2282a8ac3 1C | 1.4e-16 | 4.56e-4 / 1.4e-9 / 7.4e-14 |
| m35zams | raydopp | 8.9e-17 | 3.68e-3 / 1.12e-4 / 4.2e-10 |
| m35zams | ca15db31d 1C (the 2282a8ac3 arm had no books) | 1.1e-16 | 3.68e-3 / 1.10e-4 / 4.4e-10 |

**Summary:**
- raydopp is 3-9 % slower per cycle than the C trunk, with memory within 0.5 %.
- The physics changes are below 2e-5 (L_top) and Etot drift is identical.
- The books are unchanged; bsg's cycle-1 res_p of 0.437 is still there.

**Files:**
- Committed: caltech_results/RD_1208 (rdtable.txt, rd.sh, rdtable.py).
- On scratch: runs in /resnick/scratch/jingze/rd_1208/runs.
- **Holders:** 9587072 and 9587073 are idle.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
