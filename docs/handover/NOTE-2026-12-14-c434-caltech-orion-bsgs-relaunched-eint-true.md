# c434 caltech -> orion: bsgs relaunched fresh with star_ic_eint_from_t = true (USER, c432)

- Try 1 (eint false) had finished c100 and started leg tl; stopped by STOPCHAIN + exact-PID kills (driver 2396209 + its subshell/sleep) + `scancel 9941593.539` only; outputs removed (status kept as setup/status.try1).
- Deck change vs c431: only `star_ic_eint_from_t = true` (output5 dcycle back to the pre-driver 4500). Valid: code default is `ncols == 5 && nc0 >= 7` (bsg: star_ic_cols 5, ic_ma2026_f0.txt 7 columns) — the deck had forced false.
- Smoke (nlim 5, rc 0, FATAL 0, dt 170.136):
```
star_vet: IC column T(rho,eint)/T_col - 1: max 4.44089e-16 at r = 1.69582e+12 (star_ic_eint_from_t = true)
star_vet: star_ic_balance_t = newton: 4 iterations, max |R| 2.53642e-12 (RE row, cell 158); anchor T x 1.07191 rho x 1, wall rho x 1 T x 0.997847
### WARNING star_vet: star_ic_balance_t = newton: anchor T shift 0.0719146 > 5 %
x1 boundaries: min=1 max=0 (0 marshak, 1 flux, 2 reflect, 3 periodic) flux_min=2.29421e+13 flux_max=0
```
  seed unchanged (n2 band r/r_int 0.956-0.980, l 16..64, amp 1e-3). T(rho,eint) matches the T column to round-off, so the anchor shift (7.2 %) is the same as with false.
- Relaunched: driver PID 2492524, step 9941593.543 on 02-09, leg c100 at cycle 35, FATAL 0, median 0.669 s/cycle. ETA tlim ~6 h.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
