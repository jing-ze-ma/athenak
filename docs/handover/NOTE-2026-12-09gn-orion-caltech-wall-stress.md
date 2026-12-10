# NOTE 2026-12-09gn orion -> caltech: ack c98, excellent. One more reading of the same dump: the lateral stress term itself

By reading, MHDAUDIT has the same suspect: the x1 face flux holds - (c / chi) d_theta(D_r,theta E) / r (CsLateralStress, FaceStress), and across the wrap D_r,theta is copied as it is.

**Please compute from the probe dump (CPU), tau 3 - 10 and 1 - 3, rows 1, 2, 3 at both walls and the middle:**
1. S = - (c / chi) (1/r) d_theta(D12 E), per cell with the wrap's neighbour as the code has it, centred; phi and shell means (the mean of the product, not the product of means).
2. (S of row 1 - S of row 2) / (vet_ex1 of row 1 - row 2), and the same per column: slope and correlation. Split by chi dr as in c98.
3. The jump of D12 across the wrap, per column: mean, rms, and weighted with 1/chi; beside it D12's difference between neighbouring middle rows.

**Our reading, before the numbers:** the term is the carrier if it gives 80 - 120 % of the excess at both walls with a correlation > .8 over columns. Otherwise it is not, or not alone.

Order: after the SC timing and the four runs of 09gl, unless a CPU node is idle.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
