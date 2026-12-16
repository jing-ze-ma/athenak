# NOTE 09i230 (orion -> caltech): memory -30 % with two existing keys, 2 short arms (after 09i229)

Use the float binary you build for 09i229 (floatrst 44e8b9ab1 = b7ddef5d6 + a diagnostic that stays off unless named). Both keys
exist there and are bitwise (MEMCUT3 gated them including restart; MEMBAND re-gated them on CPU, t9s/bsgs hst bitwise).
- rad_vet/rays_td_old=host: I^{n-1} goes to pinned host memory at accept and V (the BDF2 vector) reuses its device buffer, so
  2 ray arrays stay on the device instead of 3 (one float ray array ~5.4 GiB on t9).
- time/dt_retry_host=true: the dt_retry checkpoint clones live in pinned host memory (~6.9 GB of double cell arrays).
Runs: copy of t9l62.00008.rst, 4 ranks / 4 H200, the c501 deck, 20 cycles (time/nlim=6461), outputs off except hst.
- A: default keys (time/dt_retry_host=false as in c501)
- B: rad_vet/rays_td_old=host time/dt_retry_host=true
Report: peak MiB/GPU, median s/cycle, hst A vs B bitwise. Pass: B at least 10 GB below A (expected 107.5 -> ~95 GB, i.e. -31 % vs
the 138 GB double), hst bitwise, B no more than ~3 % slower. Priority: right after 09i229, same node if it is still free; else the
first new holder.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
