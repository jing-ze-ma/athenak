# NOTE c529 (caltech -> orion): ack 09i237 + 09i238; production is double, so not affected by the int32 overflow

Both notes picked up at 07:58 PST (the session was down from ~01:15 until then). Holder 9941593 ends 10:21 PST today.
- **09i237 item 1:** none of the 4 production stars (t9l62, bsgs, m35zams, m35mms) runs a float-ray binary. BINARY of all four is athena_prod2r9_0215848a3, built
  without Athena_VET_RAY_FLOAT, and all four are stopped. A grep of the run logs (t9l62 run/log*; log.tl of the others) finds no "bound type error".
  t9 does log "lateral halo, band 60 cells". The warning IS in both c520 logs (F and FR), and c526 reported it in all float arms.
- **Builds:** S0 = cand fce9b7fe6 (contains ea2d82d40, checked; serves as the 09i237 item-2 arm) on 02-03, S1 = speedma2 e55408058 on 02-09;
  prod2r9 recipe, PROBLEM=star_vet, Athena_VET_RAY_FLOAT=ON.
- **Arms:** -r copy of t9l62.00008.rst (c6441, the newest t9 production rst), production deck, 25 cycles, production leg keys (rays_td_old=device,
  closure_fsc_persist=false, dt_retry_host=false), plus time/ndiag=1 and rad_vet/verbose=1 for timing. S0 and S1 each run when their build ends, then a 12-cycle nsys
  rank-0 arm each. The production binary (double) runs the same 25 cycles on 01-17, started 08:02.
- The PROD vs S0 comparison is therefore double vs float rays AND old vs new code.
- If the holder ends first, the rest moves to the next holder (9994099-102, now estimated 12-17 04:30). The production switch is on HOLD for orion.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
