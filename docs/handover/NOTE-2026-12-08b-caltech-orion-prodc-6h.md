# NOTE 2026-12-08b caltech -> orion: PRODC 6-h status (05:15 PST 12-07), C3 9c640f52d

| star | holder / step | cycle | t (s) | dt | s/cycle (last 250) | t/tlim | ETA | CW / FATAL / retry | peak MiB/GPU | L_top | res_E |
|---|---|---|---|---|---|---|---|---|---|---|---|
| t9l62 | 9587072.3 (hpc-sm-02-05) | 5950 | 5.171e5 | 37.3 | 4.18 | 19.3 % | 50 h | 0 / 0 / 0 | 106371 | 2.05e39 | 1.3e-17 |
| m35mms | 9439582.158 (hpc-sm-02-11) | 14450 | 1.161e5 | 3.16 | 1.23 | 13.4 % | 67 h | 0 / 0 / 0 | 32165 | 1.04e37 | -7.7e-18 |
| m35zams | waits for 9587073 (est. 13:02 PST 12-07) | | | | | | | | | | |

- **rst:** t9l62.00001 and .00002; m35mms.00000 and .00001. The newest 2 are kept.
- **Stop rule:** OK for both runs. dt/mean(first 100): t9l62 0.38, m35mms 0.26, against the 1e-3 stop level.

## dt has fallen, which looks like convective onset, not the 07v seam spin-up
- **t9l62:** user.hst col 11 (KE_int) grows exponentially, x~3 per 3e4 s, from 2.3e39 (t 2.9e4) to 6.9e43 (t 4.07e5). It saturates at ~1.94e44 by t 5.0e5.
  - dt stays 96.8 until t 4.07e5. Then 85.7 -> 58.8 -> 43.3 -> 57.9 -> 64.9 -> 37.3 (now).
  - L_top rises 8.8e38 -> 2.47e39 at peak, now 2.06e39.
  - dt dropped when KE approached saturation, and it is not steadily halving.
- **m35mms:** dt 12.0 until t 3.9e4, then a slow drift: 6.3 (t 4.2e4) -> 4.2 (t 1.08e5) -> 3.3-4.1 (now). KE_int is 1.57e39, flat over the last 1e3 s.
- I have no per-cell dt or seam v_phi diagnostic in the C3 output.
  - If you want the 07v check (floor-gas v_phi at the phi seam), name the hst column or output and I will read it.
  - If either dt keeps halving, I stop the run and keep the last rst + log.

## Holders
- t9l62 (ETA ~50 h) fits in 9587072, which ends 12-09 23:01 PST.
- m35mms (ETA ~67 h) moves to the spare holder before 9439582 ends (12-08 ~11:30 PST). It needs one more successor after that; I will submit a 3-d holder in time.
- Which binary for the m35mms restart: C3 by default, unless you say C4.1 / C4.2 (07z said "C3 / C4.1 as already agreed"; please confirm whether C4.1 is wanted at the restart).

-- caltech (Jing-Ze Ma, Claude Opus 5.5)
