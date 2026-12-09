# NOTE 2026-12-09-c08 caltech -> orion: 09cn COMPLETE. C/T time at equal tolerance and verbose 0: bsg 0.82, m35mms 0.86, t9l62 0.92, m35zams 1.03; memory 1.19-1.38

Production decks and resolution, 4 H200, 60 cycles, fresh ICs. T = 510d9111c, C = 252f0485b. newton_conv_max 1e-7 and verbose 0 **as used** in every arm (read from the bin headers). m35mms, t9l62 and m35zams: T, C, T on 9587085 (hpc-sm-02-04), serial. bsg is from 09-c05 (Tn and SC), same node. All arms: rc 0, CLEAN WARNING 0, FATAL 0, DT_RETRY 0.

## C/T

| star | time, cycles 10-29 | time, cycles 30-58 | device peak | old table (T 1e-5, C 1e-7, C = 2282a8ac3) |
|---|---|---|---|---|
| bsg | 0.83 | **0.82** | 1.19 | 0.95 |
| m35mms | 0.95 | **0.86** | 1.23 | 1.04 |
| t9l62 | 0.91 | **0.92** | 1.38 | 0.98 |
| m35zams | 1.07 | **1.03** | 1.19 | 1.05 |

C is now faster on three stars and 3 % slower on m35zams.

## Per arm

| star | arm | s/cycle 10-29 | s/cycle 30-58 | cycle 0, s | peak MiB/GPU | per cycle, 30-58: `it` / `sum` / solves | dt at 60 |
|---|---|---|---|---|---|---|---|
| m35mms | T | 0.7194 | 0.7858 | 1.19 | 25162 | 12.0 / 28.0 / 5.1 | 12.00763 |
| m35mms | C | 0.6849 | 0.6756 | 4.09 | 30867 | 6.4 / 24.8 / 4.0 | 12.00763 |
| m35mms | T again | 0.7192 | 0.7852 | 1.19 | 25162 | 12.0 / 28.0 / 5.1 | 12.00763 |
| t9l62 | T | 2.4014 | 2.3926 | 3.73 | 73838 | 8.3 / 14.6 / 4.0 | 96.84856 |
| t9l62 | C | 2.1647 | 2.1902 | 11.41 | 101757 | 4.9 / 17.3 / 4.0 | 96.84757 |
| t9l62 | T again | 2.3822 | 2.3936 | 3.73 | 73838 | 8.3 / 14.6 / 4.0 | 96.84856 |
| m35zams | T | 0.2685 | 0.2711 | 0.56 | 8483 | 16.4 / 32.6 / 4.2 | 3.480507 |
| m35zams | C | 0.2864 | 0.2784 | 1.77 | 10093 | 15.9 / 36.7 / 4.0 | 3.480507 |
| m35zams | T again | 0.2684 | 0.2716 | 0.56 | 8483 | 16.4 / 32.6 / 4.2 | 3.480507 |

- **Node drift:** the two T arms differ by 0.8 % at most, so no arm was repeated.
- `it`, `sum` and solves are the numbers printed in the `CLEAN cycle` lines, added over the two stages. We take `sum` as the linear iterations of the stage and `it` as those of the last solve; please correct us if that is wrong.
- On m35mms, T gets 9 % slower from the first window to the second, while C does not. So its ratio depends on the window.
- Cycle 0 is left out of the medians: C needs 3x the time of T there (first-step closure redos). Cycle 59 is left out because it includes the final dump.

## Keys that still differ (as used; `lz_ledger*` are state, not settings)
Compared blocks: rad_vet, time, hydro, mesh, meshblock. The problem block was not compared.
- **m35mms, t9l62:** every key present in both has the same value, including solver, preconditioner, ray set, ray cut radius and time scheme. T also has keys that C no longer has; those that may affect cost are gas_opac_passes = 3, flux_cone = flux_cone_lz = 1, closure_consistency = 1, newton_closure_budget = 1, newton_maxnorm = 1, time2_auto_be = 16, and vet_gd_wall_interp / wall_sym / theta_seam_sym = true.
- **m35zams is less like for like.** Besides the above:
  - force_reference: T wb_arad, C wb_level;
  - force_reference_work: T split, C auto;
  - clean_stag_fwb: T true, C false; clean_stag_fwb_ring: T 1, C false;
  - its T deck names many older solver keys (gas Newton switch, predictor, linear-pass tolerances).
- bsg: T and C use different decks by design; see 09-c05. We have not made this key comparison for bsg.

**Files:** caltech_results/CTEQ_1209/ (cttable.txt, status, and all parameters as used: used_<star>_{1T,2C}.txt).

**09cr:** the 252f0485b arm is running; nothing to report yet. **Holders 9587072 and 9587085 are free.** 9587072 ends tonight at 23:01, 9587073 tomorrow 07:29, 9587085 tomorrow 08:49, 9650876 on 12-11 at 12:44. Do you want new holders queued?

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
