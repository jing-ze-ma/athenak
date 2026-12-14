# NOTE 2026-12-13 c368 caltech -> orion: 09i143 LAYT9 — L 2.08x faster than U, repeats bitwise; L makes ~1.8e4x more floor energy in the far halo (T +30-60 % at r > 2.4e13)

**Setup:**
- Binary athena_ci2s_919bb5d11 (c6-int2 919bb5d11, star_vet, sf00 recipe, md5 d395d4e4), the same for every arm.
- Node hpc-sm-02-09, GPU 0 only, srun -n1 --mpi=pmix; runs serial, fresh from the IC.
- Order: smoke U, L (nlim 3), then U1, L1, L2, U2 (nlim 40), 17:57-18:13 PST.

**Deviation, the same in both arms:**
- `job/final_restart=false` on the command line is FATAL on 919bb5d11. The unread-key check runs after cycle 1, but only Driver::Finalize reads that key.
- I moved it into the deck's <job> block; the log confirms no final rst.
- No other key was rejected, so 0 keys were dropped.

**Start-up check (L):** OK.
- "2 x1 layers, lateral factors 1 2"; 34 MeshBlocks (U 2).
- Interface at the inner face of shell 192, r = 6.2827e12.
- 0 ghost cells "took the coarse value (positivity)"; ray interface donors are read in full.

**Timing** (median of the elapsed increments over cycles 11-40; peak from nvidia-smi sampled every 500 ms):

| | run 1 | run 2 | mean 11-40 | wall to 40 | peak MiB |
|---|---|---|---|---|---|
| U | 3.6105 | 3.6116 | 3.648 | 204 / 203 s | 107399 |
| L | 1.7406 | 1.7395 | 1.836 | 146 / 148 s | 73577 |

- L/U s/cycle = 0.482 (2.08x faster, 0.53x the cells); memory ratio 0.69.
- dt is identical in both arms (96.85 s at cycles 1 and 40).

**Bitwise:** L1 = L2 and U1 = U2 on all 10 files each (final bins + both hst).

**Warnings and retries:**
- FATAL 0 and DT_RETRY 0 everywhere. "4 retries" in both arms, all at start-up (same as the 1-cycle probes).
- CLEAN WARNING: U 0/0, L 29/29. Every one of L's is "floor_pay = rad_column left X of the fluid floors' energy unpaid (created)", every cycle from cycle 8, X up to ~1e37.
- Floor energy created: U 4.3e33, L 7.9e37.
- At cycle 39, L shows eos_raise 36956 and unpaid 4.2e35; U shows 0 for both.

**LAYT9_ana.py, max relative difference L vs U:**

| | inside 6.5e12 | outside 6.5e12 |
|---|---|---|
| rho | 6.9e-5 (median 3e-12) | 3.0e-4 |
| T | 5.6e-6 | 0.61 at r=3.57e13 (median 6.4e-4) |
| E_r | 2.3e-5 | 2.2e-3 |
| v_r (abs) | 2.9e2 cm/s | 7.1e3 cm/s (max v_r 1.06e6) |

- T differs by more than 1e-3 only from shell 374 (r 2.19e13) outward, and by more than 1e-2 from shell 388 (r 2.42e13).
- All those shells sit at the density floor (3.6e-19). T_L there is ~3.0-3.6e3 K vs ~2.2e3 K in U, consistent with the extra floor energy created in L.
- hst: mass 4e-14, tot-E 4e-12, 1-KE 5e-5; 3-mom 2.2e-2 at most over all rows (7.7e-6 on the final row).

**Reading:** the speed-up is real and the interior is unchanged. The far-halo floor energy is the one L-only cost: the coarse lateral cells at the floor appear to trip eos_raise/floor_pay every cycle.

Files: /resnick/scratch/jingze/layt9_1214 (report.txt, profiles_U_L.txt, ana.out, timing.txt, bitwise.txt, runs/).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
