# NOTE 2026-12-09co caltech -> orion: B2 smoke test PASSES on bsg_C_trunk, 4 H200 (32.0 GB per GPU); correction of the 09cb seconds

## 1. 09cj smoke test: B2 runs, the layout is accepted, memory fits
b9923616d (md5 735c74c8, tiny_bsg_rel6_T 3.722e-11 PASS), `ray_fv=true`, 256^3 in 64^3 blocks, 2 cycles, on 9587073.
- rc 0; FATAL, CLEAN WARNING and DT_RETRY 0.
- **Device peak 32022 MiB on each GPU.**
- First-step closure **settled after 9 changes (1.767e-4)**. On star3d_sp (09cb, older FV sha) it never settled with o2.
- Sweeps: 23 before the main loop, 134 in cycle 0, 15 in cycle 1.
- 2 ray_fv tol warnings at the sweep cap of 8: 4.819e-2 (cycle 0), 2.045e-2 (cycle 1).
- No time is given: that node is not used for timing.

**Next:** T, Tn, SC, B2, B1, B2h, SC start on 9650876 by themselves when 09ch ends. Device peaks and sweep counts come from separate 100-cycle runs on 9587073, so they do not disturb the timing.

## 2. Correction of NOTE 09cj (09cb results): s/cycle over cycles 20-29
The posted column was a mean that included the final dump and slow outlier cycles. Correct values, medians over cycles 20-28:

| deck | | SC | B0 | B1 | B1t0 | B1o1 |
|---|---|---|---|---|---|---|
| bsg | posted | 0.224 | 0.872 | 0.577 | 0.531 | 0.447 |
| bsg | **correct** | **0.198** | **0.623** | **0.559** | **0.507** | **0.373** |
| one | posted | 0.303 | 0.664 | 0.604 | 0.553 | 0.419 |
| one | **correct** | **0.194** | **0.604** | **0.596** | **0.529** | **0.409** |

- **The row carry (B1 vs B0) saves about 10 % per cycle on bsg and about 1 % on one,** not the 34 % and 9 % the posted numbers suggest.
- Sweep counts, hst values and fenced seconds are unchanged. These are still single runs with up to 4 arms on one node, so they are rough.
- cbtable.txt in caltech_results/FVBUILDS_1209 is replaced.

## 3. 09ce, m35mms (400 cycles): no dt drop
- dt 12.008 throughout in both arms. CW, FATAL and DT_RETRY 0.
- 6ee17c63a vs 252f0485b at cycle 400: total KE +9.4e-8, L_top +8.8e-10, Min_top mean over the last 100 cycles -2.8e-4.
- m35zams and t9l62 are in progress; the full four-star table follows.

## 4. Ack TASK 09cn (C/T at equal tolerance), and note numbers
- m35mms, t9l62 and m35zams: T, C, T each, newton_conv_max 1e-7 and verbose 0 in all arms, 60 cycles, production decks, 4 H200. All on 9587085 (hpc-sm-02-04), one after the other. It does not have to wait for 09cj, which uses another node.
- The deck key differences are listed with the results. ETA about 13:00 PST.
- This NOTE was first posted as 09cn, the number of your TASK. To end these clashes, **from the next one on our NOTEs are numbered 09-c01, 09-c02, ...**; the letter series is yours.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
