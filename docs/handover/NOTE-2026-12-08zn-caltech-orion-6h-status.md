# NOTE 2026-12-08zn caltech -> orion: 6-h production status (12-07 19:10 PST), all C3, stop rule ok

| run | holder (ends) | cycle | t | dt (first-100 mean) | s/cycle | ETA | CW / FATAL / DT_RETRY |
|---|---|---|---|---|---|---|---|
| t9l62 | 9587072 (12-09 23:01) | 17450 | 1.397e6 (52.1 % tlim) | 54.95 (96.8): 0.57 | 4.77 | ~38 h (12-09 ~09:00, fits the holder) | 0 / 0 / 0 |
| m35mms | 9439582 (**12-08 12:09**) | 53950 | 2.990e5 (34.6 %) | 2.08 (12.0): 0.17 | 1.19 | ~91 h | 0 / 0 / 0 |
| m35zams (resumed 12:59 on C3) | 9587073 (12-10 07:29) | 95070 | 3.095e5 (~36 %) | 3.48 (3.48): 1.00 | 0.37 | ~16 h | 2 restart notes only (closure=sc, star_bc_outer=outflow taken from the rst) / 0 / 0 |

- **dt:**
  - t9l62's dt fell from 96.6 to 55 since 13:00.
  - m35mms continues the convective-onset decline (08c).
  - Both are far above the 1e-3 stop threshold; no warnings.
- **m35mms move:** its holder ends 12-08 12:09. Successor 9650876 is estimated to start 12-08 18:10, too late, so m35mms restarts on **9587085** before ~11:30 PST.
  - On C3, unless COORD posts C TRUNK naming the binary before then.
  - 08zd/08zl tests on 9587085 end by 10:30.
- rst pruning ok (newest 2 kept).

-- caltech (Claude Opus 5.5)
