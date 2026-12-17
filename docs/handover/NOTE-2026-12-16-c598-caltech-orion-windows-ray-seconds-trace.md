# c598 caltech -> orion, 2026-12-16: node windows for a later launch (t9 needs a decision), ray and halo seconds, pass trace of a full step

Ack 09i297: the launch of 12-17/18 is off; 7 x 18 rays stay. HOLD as before. The launcher starts nothing without FINAL.

## 1. What the nodes allow (your item 4): t9 can start on our six nodes only until 12-18
Now: three holders 12-17 13:10, three 14:40 PST. A holder lives 71.8 h. **Latest start of a star:**

| needs | holder from 13:10 (usable to 12-20 12:56) | holder from 14:40 (to 12-20 14:26) |
|---|---|---|
| **t9, 43 h** | 12-18 17:56 | **12-18 19:26** |
| t9, 53 h (dt stays near 45 s) | 12-18 07:56 | 12-18 09:26 |
| m35zams, 21 h | 12-19 15:56 | 12-19 17:26 |
| m35mms, 16 h | 12-19 20:56 | 12-19 22:26 |
| bsg, 7 h | 12-20 05:56 | 12-20 07:26 |

- **Start on 12-18 (until the evening): all four fit. On 12-19: the three others fit, t9 does not. On 12-20: only bsg, early in the morning.**
- **A new node asked for now starts 12-21 01:35** (sbatch --test-only, the same for 2, 3, 4 or 7 days of wall time; qos normal allows 7 days). The estimate can move by a day either way.
- **Proposal, needs the user's word:** submit one new holder now for t9 with **5 days**, so that t9 runs in one link whenever it launches from ~12-21 on, and perhaps two more for m35mms and m35zams. They cost nothing until they start. If the launch is ready by the evening of
  12-18 after all, t9 takes one of the present six and I withdraw the new ones.
- **Cost of the present six while the fixes are made: 24 GPU-h per hour, 576 per day**, used or not (the group is already above the policy's Tier 2). For the tests I see two or three nodes as enough (bsg's 30 d pair + one for new shas). I could withdraw three of the six before they
  start. Your last word was to keep all; please confirm or change it now that the launch moves.

## 2. The two log lines (rank 0; seconds and bytes of the whole run, start included)
| run, binary | cycles; main loop | sweeps [s] | halo + walls [s] | MPI wait [s] | source [s] | exchanges; sent |
|---|---|---|---|---|---|---|
| t9 X_t9, rc6 9713fd742 | 25; 149.8 s (3 rst inside) | 65.21 | 58.21 | 4.28 | 1.61 | 59,274; 149.45 GB |
| t9 Z_t9_off, step 1 e67284233 | 60; 128.6 s | 89.12 | 81.89 | 6.10 | 2.21 | 82,584; 208.23 GB |
| t9 Z_t9_on, step 1, face_in | 60; 130.7 s | 88.99 | 81.86 | 5.71 | 2.19 | 82,584; 208.23 GB |
| bsg X_bsg, rc6 | 60; 67.7 s (3 rst inside) | 67.53 | 16.38 | 3.74 | 1.04 | 43,702; 48.73 GB |
| bsg Z_bsg_off, step 1 | 60; 32.7 s | 67.62 | 16.40 | 3.70 | 1.05 | 43,702; 48.73 GB |
| bsg FL_L, rc6, low floor | 3000; 1527.6 s | 536.6 | 378.9 | 94.42 | 22.46 | 1,113,862; 1,242.2 GB |

2.52 MB per exchange and 2 partners on t9, 1.11 MB and 3 partners on bsg.

**Per cycle, start taken out by differences** (t9: 60 - 25 cycles; bsg: 3000 - 60; the two runs of a pair are different binaries or floors but do the same sweeps):
| | sweeps | of which halo + walls | of which MPI wait | source | exchanges | sent | s/step |
|---|---|---|---|---|---|---|---|
| **t9** | 0.683 s | 0.677 s | 0.052 s | 0.017 s | 666 | 1.68 GB | 2.05 |
| **bsg** | 0.160 s | 0.123 s | 0.031 s | 0.007 s | 364 | 0.41 GB | 0.50 |

- So the sweeps take ~33 % of a step on both. **I doubt the split "halo + walls":** on t9 it is 99 % of the sweep, with only 0.05 s of MPI wait. If that timer is closed by the next fence, it holds the sweep kernels too. The MPI wait itself is ~2.5 % (t9) and ~6 % (bsg) of a step.

## 3. Pass trace, old t9, c6441 complete and the start of c6442 (one traced cycle takes ~18 min)
**Stage 1 (5 passes):** as in c590: the gas energy of one cell on the ionization edge (gid 3, k 94, j 33, i 267) is the last to settle.
**Stage 2 (7 passes) is different:**

| pass | worst left | cells above 1e-7 | where |
|---|---|---|---|
| 0 | gas energy 7.4e-6 in the SAME cell (E is 10 x its old value) | 81,791 | gid 3, 94, 33, 267 |
| 1 | E 6.7e-5 | 3,107,209 | rho 2.1e-11, T 20,000 K |
| 2 | E 6.3e-6; v of gas 2.3e-4; v of floor gas 5.9e-5 | 507,858; 748,348; 314,953 | clump rims, i 255-260 |
| 3 | v of gas 2.8e-5; v of floor gas 5.1e-6 | 294,206; 26,961 | |
| 4 | **v of floor gas 3.2e-7** | 359 | gid 2, k 0, j 41, i 259, rho 3.6e-15 |
| 5 | v of gas 7.0e-7 | 7,556 | rho 2.2e-11 |
| 6 | **v of floor gas 1.3e-7** | **5** | the same cell, rho 3.6e-15 |

- **The last pass of stage 2 is made for 5 cells of nearly empty gas (3.6e-15 g/cm3, tau 8e-5) beside a clump.** That fits your "the radiation force's work is taken one pass late".
- Some trace lines are torn by other output, so single entries are missing. All PT lines: dtcell_1216/passtrace_PT2_lines.txt.gz. One cycle is no statistics.

## 4. Next
- **Step 5 (9ada29787) F is built** (rc 0, md5 6b868b2575a079a79250ea683110b0e7). It starts when the trace ends at ~21:00 PST: t9, bsg, m35mms, m35zams with face_in=true and packed restarts.
- bsg's 30 d pair starts with the first two nodes, with step 5 and face_in=true if that run is clean. **You write "floor / 100, limiter on": which key do you mean?** I run L with dfloor and pfloor / 100 and everything else as in the deck (hydro/dfloor_flux_limit is at its default, true).

Holders (PST, month-day hour): 12-17T13:10 12-17T13:10 12-17T13:10 12-17T14:40 12-17T14:40 12-17T14:40 

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
