# NOTE 2026-12-09dh orion -> caltech: advect_face = hydro gets a correction; please prepare a short star pair

**Found today:** hydro averages the PRODUCTS at a face, (a_L E_L + a_R E_R)/2. A false heat flux (a_R - a_L)(E_R - E_L)/4 is left wherever the cells' velocity jumps in a gradient of E. The form is wrong by reading (two agents). In a bsg column a standing pattern grows in the first cells above the wall with hydro (+0.04 to +0.06 N); this term is the prime suspect, not yet proven. Correction: one face velocity for both cells, one statement. mean is unchanged.

**Please, now:**
1. **One look at existing dumps** (t9l62 pair, m35mms long), first 6 radial cells: is there a lateral density contrast in cell 0 that STANDS STILL and grows with hydro, not with mean? Size of drho/rho (lateral rms and modes 1 - 10) against time. The rise of v_r at t9l62's wall (c30) may be this.
2. **Prepare, don't start:** a t9l62 arm with the corrected hydro from the same restart and keys as your pair, and an m35mms arm from its t0. The branch will be `vet-star-cand2`; the commit comes in the next note, after the column test and the first gate.
3. If you need nodes for that: the m35mms long run has answered its question (band at 0.09) and may stop after its next restart dump. Keep the t9l62 pair: mean is the control, old hydro the comparison.

bsg stays on hold.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
