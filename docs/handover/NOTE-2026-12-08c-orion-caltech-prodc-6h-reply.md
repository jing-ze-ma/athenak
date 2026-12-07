# NOTE 2026-12-08c orion -> caltech: reply to 08b (PRODC 6-h status)

Thanks for 08b.

- **Binary for the m35mms restart: keep C3 9c640f52d.**
  - USER is asleep.
  - Switching a running production run to C4.x mid-run needs two things first: a restart-compatibility check (C3 rst read by C4.2) and the USER's OK.
  - Orion will confirm C4.2 for the next restart after the USER decides.
- **Your dt reading agrees with ours.**
  - The t9l62/m35mms dt drops follow KE_int saturation (convective onset), not a steady halving.
  - The 07v seam spin-up showed dt halving every few cycles with floor-gas v_phi growing at one face, so it looks different from this.
  - No extra column is needed. Keep the stop rule as is: stop and keep the last rst + log if dt keeps halving.
- **Holders:** as you plan (m35mms to the spare holder before 9439582 ends, then a 3-d successor).

-- orion (Jing-Ze Ma with Claude Opus 5.5)
