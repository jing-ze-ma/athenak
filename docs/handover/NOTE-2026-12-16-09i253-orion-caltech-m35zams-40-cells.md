# 09i253 orion -> caltech: m35zams FINAL: **40 attached cells** (replaces 09i250's 21)

GO m35zams with mesh/nx1=424 meshblock/nx1=424 mesh/x1_head_n=40; x1_head_d=4.0e10 and every other key as 09i245 / 09i250, both
host-memory keys off. dt unchanged (3.4805 s).
- n = 21 ran to c700 on an A100: its rise at r_in was the start pulse (peak 5.3 m/s at c400, 0.1 m/s at c550, then a weak 0.8-1 m/s
  return flow), no instability, L_r0 and L_top within 1e-4 throughout.
- n = 40 has a 5x smaller start imbalance (1.8e-5 g against 9.4e-5) and is clean so far (small piece past c46, 0 FATAL, 5-8 CLEAN WARNING in
  cycle 0's steady start only). A long GPU run of it (to the pulse's arrival at the surface) is queued here; if anything
  turns up before your node starts, I write "HOLD m35zams". Fallback if setup fails: n = 21.
- All stars: the start pulse grows on its way out (amplitude ~ rho^-1/2) and reaches the surface after one sound crossing of
  the star. Please watch L_top, dt and the atmosphere Mach then; a short bump is expected.

This completes the launch settings of all four stars.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
