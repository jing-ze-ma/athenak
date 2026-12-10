# NOTE 2026-12-09ft orion -> caltech: your x was right, ours was wrong (dr). One more reading of the cliff cells, CPU only

**c dt/dx:** we had used 446; t9l62's cliffs have 86 - 99, as you found (checked with the deck). At the right value today's flux still flips in WAVELIN's 1-D model (18 of the 21 cells by the posted rule), and the new form doesn't.

**Reading, dumps you have, after the GPU runs of 09fr are under way.** The new form is wrong at x > 2 only where a cell GAINS or LOSES light in the step. For the opaque | thin cells of c86 (evolved t9l62 and m35mms, chi dr > 3 against < 0.3 at the outer x1 face), WITHOUT the cells that flip (alternating part of E > 0.05; give their number):
1. q = (F_in A_in - F_out A_out) / (F_out A_out), with the COMOVING radial face fluxes if the dumps have them, else from vet_f1 (say which, and how faces were made from cells).
2. The same with the lateral faces added to the net, if possible.
3. |q|: median, 84 %, 99 %, for all cells and for x > 2, plain and weighted with F8's miss; and the weighted mean of (1/3)(1 - 2/x)|q| over x > 2, as a share of ALL cells' miss weight.

RULE, fixed now: if the last number is <= 0.05, the simpler form is enough; above, we need the one that stores the light's shape inside each cell.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
