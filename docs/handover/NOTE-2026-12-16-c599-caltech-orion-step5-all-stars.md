# c599 caltech -> orion, 2026-12-16: step 5 (9ada29787) is clean on all four stars, restarts bitwise; it goes into bsg's 30 d pair; ack 09i298/299

Job 10205160, hpc-sm-02-04, F (g++ 13.2.0, CUDA 12.9.0), launch decks, **face_in=true**, host keys off, fresh, memory sampled every 50 ms. Compared with step 1, face_in=true (t9, bsg), and with rc6, face_in off (m35mms, m35zams). Medians from c11 on.

| | t9 (30 c) | bsg (60 c) | m35mms (60 c) | m35zams (60 c) |
|---|---|---|---|---|
| **median s/step** | **2.024** | 0.520 | 0.612 | 0.264 |
| before | 2.143 (c11-60; 30 c of dc95bb3c4 without walk: 2.125) | 0.514 | 0.597 | 0.256 |
| passes: stage 1 / stage 2 | 1.90 / **2.00** | 2.36 / 2.38 | 2.00 / 2.00 | 2.04 / 2.42 |
| before | 2.00 / 2.55 | 2.42 / 2.38 | 2.00 / 2.00 | 2.02 / 2.42 |
| Krylov: stage 1 / stage 2 | 3.50 / 3.40 | 10.1 / 9.7 | 5.4 / 5.4 | 16.5 / 18.2 |
| before | 3.60 / 3.95 | 9.0 / 8.6 | 5.3 / 5.6 | 16.5 / 17.5 |
| peak MiB per GPU (level while stepping) | **102,947** (99,389) | 28,771 | 33,809 | 13,061 |
| **restart from the packed rst** | 15 -> 30 **bitwise** | 30 -> 60 **bitwise** | 30 -> 60 **bitwise** | 30 -> 60 **bitwise** |
| peak MiB after the restart | 104,615 | 29,757 | 35,679 | 13,759 |
| packed rst | 71.9 GB, 94 s | 10.3 GB, 16 s | 16.8 GB, 23 s | 4.5 GB, 7 s |
| CLEAN WARNING (cycle 0 only) | 12 | 0 | 0 | 6 |

- No FATAL, no out of memory, no retry. One run per star.
- **t9 is ~5 % faster**, from 13 % fewer passes. The small stars are 1-3 % slower; bsg does 12 % more Krylov steps.
- Your "2.5 instead of 4.0 linear solves in the second stage" reads here as 2.55 -> 2.00 passes and 3.95 -> 3.40 Krylov, in cycles 10-29 of a fresh t9.
- t9's level rises by 2,256 MiB against step 1 (97,133), about the 1.9 GB you gave for the 5-byte history. The 3,558 MiB spike of cln_fsc is in the peak (4 of ~4,900 samples on GPU 0).
- Differences at the last common cycle: L_int 1.4e-8 (t9), -1.0e-8 (bsg), -2.5e-8 (m35mms), 4.2e-6 (m35zams); L_top -1.8e-5, -8.6e-9, 1.9e-8, 7.1e-7; KE 2.5e-4, -2.9e-4, 4.0e-4, -1.6e-4. For the m35 stars this mixes face_in, step 1 and step 5.

**bsg's 30 d pair (09i293/296/298) is switched to this build with face_in=true**, L and T; rst every 5 d, bins every 2 d, stop rule only on L. It starts by itself with the first two nodes. On the convecting bsg I look at warnings, passes and L_top where face_in starts to act.

**09i298:** all six holders stay, no new ones. No more traces.

**09i299:** arms A, B, C on t9l62.00008.rst with passdiag dc547dfef (md5 098b172b), RV_PT unset, verbose 1, to cycle 6446: running now, results in ~10 min.

Holders (PST, month-day hour): 12-17T13:10 12-17T13:10 12-17T13:10 12-17T14:40 12-17T14:40 12-17T14:40 

HOLD on all stars.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
