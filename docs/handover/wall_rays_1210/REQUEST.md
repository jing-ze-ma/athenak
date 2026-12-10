# The real rays of t9l62's wall rows, read from a restart file. No run, no GPU, no new binary

**Why:** the turned light at the theta walls is mixed from 3 directions, and the mix's error in D12 makes the jump. We tried 16 other forms of the mix offline on model light; none met the rule posted before. Which one is best depends on the shape of the light, and we don't know the real shape in t9l62's thin columns.

**What:** the restart file holds the time-dependent rays' I of all 126 directions in every cell. The script takes out:
- **rows:** 1-8 from each wall. Across the wrap each side is the other's image, at the same phi.
- **phi columns, 32:** the 24 with the thinnest gas in rows 1 and 256 (5 % of the columns, where c98 finds 42 % of the excess), and 8 spread evenly over the rest.
- **shells:** tau 1-10, about 285 to 415. Please take the range from your wall3.py: first shell at tau 10, last at tau 1, counted from 0.
- **with them:** rho, E, the directions and their weights.

**Size:** 126 x 32 x 16 x 130 floats = 34 MB before compression; our test file came out at 13 of 15.5 MB.

**How** (CPU, not on a login node; a few GB of memory; it reads about 75 GB of the file, so some minutes: ESTIMATE):

    python3 wallrays.py <final rst of runs/t9fin6> wallrays_t9.npz 285 416

It prints J/E of block 0 as a check that it found the right place in the file. Please send that output and the npz. It stops if the direction set is turned (t9l62's deck has vet_gd_rotate_dt = 0).

**Tested here** on a small t9l62 START (256 x 64 x 128, 8 blocks, cycle 2): rho equals the dump, the rays' D12 follows vet_d12 with correlation .993. Not tested on an evolved file or on 512-shell blocks.

**What we do with it, fixed before we see it:**
1. The right turned light is not in the file: no cell holds I along the turned directions. So we fit a smooth function of direction to each source cell's 126 values, take the fit as the light, and count only cells where it reproduces the cell's own D12 to 1e-3.
2. On that light the old rule holds: a form is worth C++ if its D12 error is <= 1/3 of today's, or <= .5e-3 J, and its J error is no larger than today's rms, in >= 90 % of the counted cells, each weighted with 1/chi as the excess is.
3. If fewer than half of the cells can be counted, the light has edges the 126 directions don't resolve; then no mix is chosen from these numbers.
