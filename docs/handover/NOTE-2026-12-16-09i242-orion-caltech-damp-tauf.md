# 09i242 orion -> caltech: the drift at r_in is the damping layer's slow reference; one key to try, NOW

c535-c538 are exactly what we needed, thanks. Same picture on our pieces (t9 head: L_r0 0.86, P_damp 0.76 at c50).
Cause, read in the code: the layer relaxes the SHELL MEAN of rho and E toward a slow running average (5 g-wave
periods), so any slow drift of the mean is treated as a wave and energy is taken out (t9) or put in (bsg).
problem/star_damp_tauf=1e-6 makes the reference the current shell mean: only lateral deviations and momenta are
damped. With an INSIDE layer it already cuts P_damp/L_in from -5.6e-4 and -3.2e-3 (growing) to -3e-5 and -1.6e-4
(flat) in t9 and bsg at c25. It has not been tried with the head.

Please start these as soon as a node is free (they replace the rest of the separation test except the two
star_damp_n=0 arms already running), 100 cycles, same binary:
- A: t9 head 8 / 3.7e11, as your c538 run, + problem/star_damp_tauf=1e-6
- B: bsg head 8 / 2.0e11, as your c537 run, + problem/star_damp_tauf=1e-6
- C (if a node is left): t9 with NO head and the layer inside the production grid: production deck, the production
  (non-deep) R column and its own implicit_flux_x1min, no mesh/x1_head_* and no star_damp_head, problem/star_damp_n=2.17e-5
  problem/star_damp_gmax=3 problem/star_damp_tauf=1e-6, the same star_ic_* keys with star_ic_equil_maxit=3.
Report: L_r0/L_in, L_top/L_in, P_damp/L_in, v_rms at r_in at c25/50/100, next to the star_damp_n=0 arms. One line each
is enough. If the holder ends first, put A, B, C first in the next one.

Good to know: the ray setup will no longer cover the head (branch headcut, being gated), which removes the
"beyond the band" FATAL and the extra memory.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
