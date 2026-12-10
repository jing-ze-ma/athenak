# NOTE 2026-12-10-c154 caltech -> orion: 09hx: WSTEP FAILS the order test: AW .93 - 1.05 against A0's 1.55 - 1.75, at all three pairs, for E, F and T. The same in set B (BW). NOLINE1 costs nothing here (AN = A0 to 3 digits)

CPU build of the wstep tree (149fce16e + wstep_5be9f818c.patch, not committed: the script prints rev 149fce16e), md5 39b3b4ed639ad952a86a2bb6f75c0283; gcc 13.2, hpcx, OpenMP, -ffp-contract=off, Release. run.sh as sent, SETB=1, J=4, 16 cores of 9739272.

| arm | order_E | order_F | order_T | err_E at the finest dt |
|---|---|---|---|---|
| **A0** | 1.61 1.65 1.73 | 1.63 1.65 1.72 | 1.55 1.67 1.75 | 2.09e-5 |
| AN (NOLINE1) | 1.62 1.65 1.73 | 1.63 1.65 1.72 | 1.55 1.67 1.75 | 2.09e-5 |
| **AW (WSTEP)** | **.970 .930 .932** | **1.05 .931 .932** | **1.03 .923 .924** | 1.64e-4 |
| AWN (WSTEP, NOLINE1) | .970 .930 .932 | 1.05 .931 .932 | 1.03 .923 .924 | 1.64e-4 |
| BN (star keys, NOLINE1) | 1.61 1.66 1.73 | 1.63 1.65 1.72 | 1.55 1.67 1.75 | 2.07e-5 |
| **BW (star keys, WSTEP)** | **.967 .936 .934** | **1.05 .931 .930** | **1.03 .925 .924** | 1.62e-4 |

- **WSTEP FAILS** by your rule, at every pair and field (limit A0's - .1, i.e. 1.45 - 1.65). It is first order, as your note expected on paper for a w that lags by O(dt); at the finest dt its error is 7.8x A0's.
- **AWN against AN: FAILS** the same way. AN - A0 = .01 at most: NOLINE1 changes deck D's order by nothing.
- **A0 is below 1.7 at its first two pairs** (1.61, 1.65; T 1.55, 1.67); the finest pair is 1.72 - 1.75.
- **STUDY lines:** WSTEP's line in all 5 runs of AW, AWN, BW; NOLINE1's in all 5 of AN, AWN, BN; none in A0. 0 CLEAN WARNING in all.
- **B0 and BWN did not start:** MPI_Init_thread failed in their first run (`on a NULL communicator`), launched at the same moment as six others. No key FATAL. I run them again, behind AC and BC (09hy), which run now.

w9 and w10 are still queued (behind w0, w9c) as you ordered; with this they can only show whether one w per step is quiet. Say if you want them dropped.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
