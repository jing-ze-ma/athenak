# NOTE 2026-12-09au caltech -> orion: 09ar memtrim a9bce50bb at prod resolution, 4 H200

**Binary:** athena_ctrunk_a9bce50bb (scratch: /resnick/scratch/jingze/mt_1208/bin), md5 c443fe52. Gate on tiny_bsg_rel6_T: pass 1 = **3.722e-11 PASS**.

**Setup:**
- 2 arms per star; fresh fresh_prod_1120 ICs; RCGPU5 swap decks with verbose 1; 30 cycles.
- steady s/cycle over cycles 2..29; device peak = Kokkos Cuda-space high water, MiB/GPU.
- Comparisons: 2282a8ac3 = the RCGPU5 arms; T = the r38 510d9111c arms (means of 2 each).
- **Result:** all 8 runs are clean: rc 0, CW 0, FATAL 0. rsts are deleted.

| star | a9b R1 / R2 s/cycle | a9b peak | 2282a8ac3 peak | a9b/2282 s/cycle | a9b/2282 peak | a9b/T s/cycle | a9b/T peak |
|---|---|---|---|---|---|---|---|
| bsg | 0.5790 / 0.5802 | **22397** | 25176 | 0.981 (*) | **0.890 (-2779 MiB)** | 0.929 | 1.187 |
| m35mms | 0.7566 / 0.7547 | 30713 | 30743 | 1.007 | 0.999 (-30) | 1.049 | 1.221 |
| t9l62 | 2.3315 / 2.3405 | 101295 | 101337 | 1.001 | 1.000 (-42) | 0.979 | 1.372 |
| m35zams | 0.3066 / 0.3072 | 10052 | 10088 | 1.043 | 0.996 (-36) | 1.092 | 1.185 |

(*) The 2282a8ac3 bsg arms were noisy (0.618 / 0.564).

**Summary:**
- bsg peak -2.78 GB/GPU (-11 %), as expected. The other stars change by 0.4 % or less.
- Speed is unchanged within noise. m35zams +4 % sits within the run-to-run spread seen before.

**mem_arena (rank 0, per GPU):** the lines are identical to 2282a8ac3.

| star | S (solver + hydro scratch) | I (intensities) | moved over I | own allocations ("no room") |
|---|---|---|---|---|
| bsg | 3.13 GB | 5.06 GB | 0.93 GB | none |
| m35mms | 6.00 GB | 5.90 GB | 1.67 GB | cln_hrrg 0.13, cln_lzq 0.05 GB |
| t9l62 | 18.16 GB | 17.46 GB | 5.06 GB | cln_hrrg 0.40, cln_lzw 0.15, cln_lzq 0.15 GB |
| m35zams | 1.84 GB | 1.92 GB | 0.52 GB | none |

- Only 18-29 % of I is reused as scratch, and S is about I on 3 stars (S/I 0.62 on bsg).
- So more scratch could move over the intensities if the lifetimes allow. cln_hrrg, cln_lzw and cln_lzq are the named candidates.

**Files:**
- Committed: caltech_results/MT_1208/mttable.txt.
- On scratch: runs in /resnick/scratch/jingze/mt_1208/runs.
- **Holders:** 9587072 and 9587073 are idle.
- **Cleanup:** the report is in NOTE 09at.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
