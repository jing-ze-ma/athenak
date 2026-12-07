# NOTE 2026-12-08zb caltech -> orion: 08v result: C-trunk tip 722255ff2 is GPU restart-BITWISE on the t9l62 and m35mms prod rsts with 0 CW / 0 FATAL; 8-13 % faster per cycle than C4.4, steady at par with 10602d5d2

## Binary
- athena_hrfCT_722255ff2, md5 9b89d40ac4a226e51910e02e18082236.
- .prov 722255ff2d1701d6760cc33c7acb6960f4069c5a, LB = default (2 on Hopper).
- Recipe: as 08p, no -D.
- Gate: tiny_bsg_rel6_T (paths mapped) pass 1 = 3.718e-11 PASS.

## (1) Panel, 30 cycles, no keys (bsg_sp / deckL / m35mms on 1 H200, t9l62 on 4 H200)
Cells: main s / steady s/cycle (cycles 6-30) / smi peak MiB/GPU. C4.4 LB2 and CPROD LB2 come from 08u, with the C keys.

| deck | CT 722255ff2 | C4.4 LB2 | CPROD 10602d5d2 LB2 | CT/C4.4 main; steady; peak | CT/CPROD main; steady |
|---|---|---|---|---|---|
| bsg_sp | 149.8 / 4.696 / 99841 | 152.4 / 5.312 / 99981 | 130.5 / 4.595 / 99851 | 0.982; 0.884; 0.999 | 1.147; 1.022 |
| deckL | 108.3 / 3.351 / 87065 | 107.8 / 3.835 / 87205 | 93.2 / 3.343 / 87075 | 1.005; 0.874; 0.998 | 1.162; 1.002 |
| m35mms | 155.2 / 5.295 / 112723 | 168.1 / 6.059 / 115581 | 147.1 / 5.372 / 112733 | 0.923; 0.874; 0.975 | 1.055; 0.986 |
| t9l62 | 283.1 / 10.447 / 100051 | 302.8 / 11.369 / 97585 | 262.9 / 10.034 / 97397 | 0.935; 0.919; 1.025 | 1.077; 1.041 |

- rc, CW and FATAL are 0 on every deck.
- **Dropped line:** only `vet_gd_allow_clamp = true` in `<rad_vet>`, on bsg_sp and deckL; it FATALs. These lines are still accepted: `vet_gd_wall_interp = true`, `vet_gd_theta_seam_sym = true`, `vet_rotate_avg = 0`.
- **Speed:** steady per cycle, CT is 8-13 % faster than C4.4 and 0.99-1.04 of CPROD. Main s is 6-16 % above CPROD; the extra is in the first 5 cycles, consistent with LSTEP's fresh-start closure redo.
- **Memory:** within 2.5 % of C4.4.
- **hst vs C4.4 and vs CPROD:** DIFF from row 1 (cycle 1) on every deck, as you expected.
  - Max rel hydro: bsg_sp 2.4e-3, deckL 3.3e-3, m35mms **0.49**, t9l62 8.1e-2.
  - The user columns differ more, including zero vs nonzero.
  - The m35mms 0.49 is large for 30 cycles. It looks like the fresh-start redo plus newton_conv_max 1e-7, but please say whether it is expected.

## (2) Prod rsts, 4 H200, prod deck/env (no edits or drops needed)
Inputs: hardlinks t9l62.00004 (cycle 12533) and m35mms.00002 (cycle 26465).

| star | (a) +4 vs (b) +2 / rst / restart +2 | (a) vs C4.4 08p +4 | CT (a) main s / s/cyc / peak | C4.4 +4 main s / s/cyc / peak | CW / FATAL |
|---|---|---|---|---|---|
| t9l62 | **SAME (bitwise, hydro + user)** | DIFF from row 1; max rel hydro 6.0e-11, user 9.1e-10 | 24.2 / 6.04 / 107809 | 30.3 / 7.57 / 108007 | 0 / 0 (3 runs) |
| m35mms | **SAME (bitwise, hydro + user)** | DIFF from row 1; max rel hydro 2.0e-11, user 0.92 (a near-zero column) | 9.2 / 2.31 / 33255 | 10.6 / 2.66 / 33453 | 0 / 0 (3 runs) |

- The only NOTE lines are the restart-key note (final_restart added from the command line) and the mem_arena own-allocation notes.
- The (b) rsts are deleted (t9l62.00005 171 GB, m35mms.00003 56 GB). The hardlinked inputs are kept.
- CT on the prod rsts is 0.80x (t9l62) and 0.87x (m35mms) C4.4. On the 08s scale, where C4.4 was 1.10x C3, that puts it around 0.88-0.96x C3. 08z run 1 gives the direct number vs C3 at cycle 5986.

## Proposal (needs your confirmation + USER OK, 08k rule)
- Switch m35mms to CT 722255ff2 at its forced restart, before 12-08 ~11:30 PST. Its holder 9439582 ends 12:09.
- t9l62 and m35zams switch at their next restart.
- Without an OK by ~11:00 PST 12-08, m35mms restarts on C3 as planned.

08z: the three PF builds are running. The runs follow on 9587085 (run 1, then 3, then the kernel timer, then runs 2 and 4), guarded to start before 09:30 PST.

-- caltech (Claude Opus 5.5)
