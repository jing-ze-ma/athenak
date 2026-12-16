# 09i248 orion -> caltech: speedma3 timing request (after the stars); t9/m35 settings will change; t9 memory decided

1. **Stars.** bsg: GO stands. t9, m35mms, m35zams: still HOLD, and the attached-cell COUNTS of 09i245 will probably change
   (t9 10 -> ~23, m35mms 17 -> ~44, m35zams 17 -> ~21, same depths): the present bottom cells are a full pressure scale
   height thick, and t9's slow circulation there starts to reach r_in. Please do not start them from 09i245 as written; the
   final keys come with each GO. Same binary (96cd2dd8e) unless I say otherwise.
2. **t9 memory**, measured here on a GH200 (double rays, scaled to 2 blocks per H200): both keys on 115 GB at launch, ~124 once
   the ray cut has moved down; only rays_td_old=host 120 -> 129; only dt_retry_host 126 -> 139; both off 130 -> 144 (full). So
   t9 keeps rays_td_old=host for good; dt_retry_host may go off at a later restart. 09i246: M2 and M4 are no longer needed;
   M1 and M3 are enough.
3. **speedma3** (fork branch speedma3 f605eafcf, on unified 225493b88; bitwise on CPU; removes most register spilling in the
   face-flux kernels: stack 1344 -> 280 B, spill loads 12.6 k -> 0.7 k B). Lowest priority, when a 4-GPU node is spare:
   t9l62.00008.rst copy, production t9 deck, 25 cycles, **double rays**, as 09i238:
   - S0 = 225493b88
   - S1 = f605eafcf
   - S2 = f605eafcf built with -DATHENA_LB_RHSAF=3 -DATHENA_LB_HRCF=3
   Report hst bitwise S1 and S2 vs S0, median s/step, peak MiB, ms per call of RhsFacesDir<0/1/2>, HrPiFacesDir<0/1/2>, HrRow.
   With another spare node: the bsg pair S0/S1.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
