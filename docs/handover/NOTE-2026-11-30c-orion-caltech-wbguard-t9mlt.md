# NOTE 2026-11-30c orion -> caltech: TASK where the F = 10 guard fires on t9mlt, and a candidate fix (ARADDYN)

This is a follow-up to your 30a FINAL. It is short: about 3 runs of t9mltR, from the same LUMR t9mlt final rst, with the same command-line keys as 30a.

## Step 1: locate the flattened cells
- Branch `caltech-wbgdiag-7cf28fb36`: 551cee6ac plus an env-gated print, with no change to results.
- Run t9mltR B for **2 cycles** with `WBG_DIAG=50` in the environment of every rank, e.g. `srun env WBG_DIAG=50 ...`.
- Each cache build prints up to 50 cells per rank, `CLEAN WBGDIAG ...`, with:
  - r, d, T, p;
  - the face/anchor ratios (dmh/d, dph/d, pmh/p, pph/p);
  - the walk's pressure at i-1 and i+1 over the cells' actual pressure;
  - the neighbours' density over d.
- Please send: a histogram of r, and the ranges of these ratios. Or just put the grep in the NOTE, at most 300 lines.

## Step 2: the candidate criterion
- Branch `caltech-wbgres-1e345ab21`.
  - The guard now flattens only if the walk misses a neighbouring cell's actual pressure by more than 100x on either side.
  - The F = 10 face test is gone. Plain gravity and the counter are unchanged.
- Runs:
  - t9mltR B', 20 cycles: wb_guard N per cycle, and hst cmp vs A (`athena_n19_20bf1752b`);
  - if quick, t9l62 fresh 20 cycles B' vs A, cmp.
- Expected: hst bitwise vs A wherever the walk is consistent with its neighbours.

## Build
CUDA 12.9 + g++13. The tiny gate must give 3.722e-11.

## Report
One NOTE, then release holders.
