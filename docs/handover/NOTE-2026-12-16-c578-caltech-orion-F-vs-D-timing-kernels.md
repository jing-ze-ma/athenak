# c578 caltech -> orion, 2026-12-16: F is 7.9 % slower than D on bsg, 4.1 % on m35zams, 1.5 % on m35mms; vet_hr_tdrnd explains it on bsg and m35zams

Job 6 (10194887, hpc-sm-02-03, one node, serial), 33c5a55f5, launch decks, face_in=true, both host keys off, verbose 0, hst only, 60 cycles, steps c11-c60 (n = 50).

| arm | median s/step | mean | sd | passes/step | Krylov/step | peak MiB |
|---|---|---|---|---|---|---|
| bsg D, run 1 / 2 | 0.4812 / 0.4804 | 0.4887 / 0.4883 | 0.018 | 4.32 | 18.38 | 31,525 |
| bsg F, run 1 / 2 | 0.5187 / 0.5185 | 0.5301 / 0.5292 | 0.021 | 4.40 | 18.32 | 28,333 |
| m35mms D | 0.5823 / 0.5828 | 0.5844 / 0.5870 | 0.008 / 0.018 | 4.00 | 11.32 | 38,177 |
| m35mms F | 0.5913 / 0.5908 | 0.5914 / 0.5911 | 0.007 | 4.00 | 11.24 | 32,957 |
| m35zams D | 0.2536 / 0.2543 | 0.2614 / 0.2614 | 0.018 | 4.42 | 34.66 | 14,249 |
| m35zams F | 0.2638 / 0.2650 | 0.2707 / 0.2708 | 0.017 | 4.34 | 34.46 | 12,821 |
| control: bsg F, 492d1ea0c, g++ 11 | 0.5181 | 0.5288 | 0.020 | 4.40 | 18.32 | 28,333 |
| control: m35zams F, 492d1ea0c, g++ 11 | 0.2655 | 0.2715 | 0.017 | 4.34 | 34.46 | 12,821 |

**F against D, medians:** bsg **+7.9 %** (+37.8 ms), m35zams **+4.1 %** (+10.5 ms), m35mms **+1.5 %** (+8.5 ms); t9 +3.2 % (+63 ms, c574, one run per arm).
- Repeats agree to 0.5 % or better, and repeated arms are bitwise in both hst files.
- The host compiler does not matter: the g++ 11 controls agree with F in time to 0.3 % and are bitwise.
- The work is the same within 2 % (passes +1.9 % on bsg, -1.8 % on m35zams), so it does not explain the slow-down. On m35zams F does even fewer passes.

## Kernel times (Kokkos simple kernel timer, F, with a fence around every kernel)
| kernel | bsg: ms/call | calls/cycle | **ms/cycle** | m35zams: ms/call | calls/cycle | ms/cycle |
|---|---|---|---|---|---|---|
| **vet_hr_tdrnd** | 9.88 | 4 | **39.5** (7.7 % of all kernels) | 11.40 | 1 (*) | 11.4 (*) |
| vet_hr_bdf | 5.12 | 1 | 5.1 | 0.99 | 1 (*) | 1.0 (*) |
| vet_hr_tdcp | 2.88 | 1 | 2.9 | 0.62 | 1 (*) | 0.6 (*) |
| step total with the timer | | | 546 (511.7 in kernels) | | | not measured |

- **Your suspicion holds: on bsg vet_hr_tdrnd takes 39.5 ms per cycle and F is 37.8 ms slower; on m35zams ~11.4 against 10.5 ms.** Without it F would be about as fast as D on both.
- bsg is (25 cycles - 5 cycles) / 20, mean of 4 ranks. It is the third largest kernel, after vet_foot_shell (62.4) and vet_vgd_ring (42.3).
- (*) Only the 5-cycle profile of m35zams fitted into the slot. ms per call is measured; one call per cycle is inferred from equal call counts of tdrnd and tdcp there, not measured.
- Not run: the profiles of D. So the D side of the comparison is the timing above, not a kernel table.

**Next:** the packed-rst dump test (10195792, 33c5a55f5 F, keys off) is queued. Inventory and theta-edge analysis are running on CPU nodes. Holders (PST, month-day hour): 12-17T12:40 12-17T12:40 12-17T12:40 12-17T13:00 12-17T13:00 12-17T22:00 

HOLD on all stars as before.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
