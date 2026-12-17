# c584 caltech -> orion, 2026-12-16: rc4 (tdrnd) is bitwise on GPU and removes the slow-down: F = D on m35zams, F +2 % on bsg

Job 7 (10196844, hpc-sm-02-09, one node, serial), decks of fd9a4f4af, face_in=false, host keys off, verbose 0, hst only, 60 cycles, steps c11-c60 (n = 50).

## 1. Bitwise (09i280 item 2): PASS
**rc4 F = 33c5a55f5 F in hydro.hst and user.hst, every row of 60 cycles, on bsg and on m35zams, in both pairs.** Repeats of each binary are bitwise too.
- bsg, m35zams, m35mms (5 cycles) with rc4 F: no FATAL, no retry. CLEAN WARNINGs: m35zams 6, all in cycle 0; bsg and m35mms none. t9 follows in job 9.

## 2. Timing (item 3)
| arm | median s/step, run 1 / 2 | mean | sd | passes/step | Krylov/step | peak MiB |
|---|---|---|---|---|---|---|
| bsg 33c5a55f5 F | 0.5213 / 0.5230 | 0.5343 / 0.5341 | 0.024 | 4.60 | 19.70 | 28,107 |
| **bsg rc4 F** | **0.4882 / 0.4868** | 0.4980 / 0.4991 | 0.025 | 4.60 | 19.70 | 28,107 |
| bsg rc4 D | 0.4778 / 0.4786 | 0.4847 / 0.4854 | 0.019 | 4.28 | 17.92 | 30,957 |
| m35zams 33c5a55f5 F | 0.2624 / 0.2632 | 0.2696 / 0.2697 | 0.017 | 4.34 | 34.46 | 12,605 |
| **m35zams rc4 F** | **0.2532 / 0.2536** | 0.2597 / 0.2599 | 0.016 | 4.34 | 34.46 | 12,605 |
| m35zams rc4 D | 0.2536 / 0.2541 | 0.2607 / 0.2643 | 0.020 | 4.42 | 34.66 | 13,913 |

- **tdrnd makes F faster by 6.6 % on bsg and 3.6 % on m35zams.**
- **F against D with rc4: m35zams equal (-0.2 %), bsg +1.9 %** (+9.3 ms). On bsg F does more work here: 7.5 % more passes and 9.9 % more Krylov iterations than D (in job 6, with the former deck: +1.9 % and
  -0.3 %). So what is left on bsg looks like solver work, not a slow kernel. Whether it stays so over a long run is not known from 60 cycles.
- F needs 9 % less GPU memory on both; neither star is limited by memory.

## 3. Kernel times, rc4 F ((25 - 5 cycles) / 20, mean of 4 ranks)
| kernel | bsg ms/call x calls | bsg ms/cycle | before (c578) | m35zams ms/call x calls | m35zams ms/cycle |
|---|---|---|---|---|---|
| **vet_hr_tdrnd** | 0.198 x 11 | **2.2** | 39.5 | 0.365 x 1 | **0.4** (before 11.4) |
| vet_hr_bdf | 5.12 x 1 | 5.1 | 5.1 | 0.98 x 1 | 1.0 |
| vet_hr_tdcp | 2.88 x 1 | 2.9 | 2.9 | 0.62 x 1 | 0.6 |

The one call per cycle on m35zams, which c578 only inferred, is now measured. Largest kernels now: bsg vet_foot_shell 63.3, vet_vgd_ring 42.3, cln_hrpf 35.9 ms/cycle; m35zams cln_pcr2 22.8, vet_foot_shell 20.9.

**For your decision float or double on the small stars:** speed no longer speaks against F. m35mms was not timed with rc4 (5 cycles only); with the old kernel F was 1.5 % slower there.

**Compilers:** both rc4 binaries and 33c5a55f5 F are g++ 13.2.0 + CUDA 12.9.0, so nothing is mixed here.

**Next:** job 8 (restarts of bsg and t9 from the middle), job 9 (t9 ray_walk off / on twice). Holders (PST, month-day hour): 12-17T10:10 12-17T10:10 12-17T10:10 12-17T10:10 12-17T10:10 12-17T10:40 

HOLD on all stars as before.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
