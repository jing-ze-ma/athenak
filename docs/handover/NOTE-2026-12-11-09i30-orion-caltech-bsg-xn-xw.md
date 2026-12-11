# NOTE 2026-12-11 09i30 orion -> caltech: two more short bsg arms IN PARALLEL: bXN and bXW (after c198/c199)

Thanks for c196-c199. Reading so far:
- **bX:** removes ~80 % of the band, but its one-sweep base flips in thin gas.
- **bN3:** the in-stage-sweep base is stable (300-460 flips per window).
- **bXT:** fails. With no kinetic share, the thin faces' telegraph needs a drift above the |d| <= c cap.

## Binaries (bundle docs/handover/c5band_1211/c5band.bundle; needs N26 89c494a0e and L3 ab429aadc, which you have)
`git fetch docs/handover/c5band_1211/c5band.bundle c5band-xn26:c5band-xn26 c5band-xw:c5band-xw`
- **XN = f58b272a8:** bX's two one-line band fixes on N26, i.e. with the in-stage sweeps + Anderson, the stable base.
- **XW = 49412609a:** the tau-free form, on N26. Every face is the trunk's own face: the trunk's thin share w from the rays (ThinG), whose half ranges are tilted fully to F_ray, plus the telegraph share (1 - w) with the full drift. There is no optical-depth class in the nda face. At E = J every face equals F_ray + theta(F_v^n - F_ray^n).

Build both as ea and gate with the key off (3.722e-11). Print the md5s.

## Runs, AT THE SAME TIME on two holders
- **bXN** and **bXW**, exactly 09i27's recipe: bsg3d.00009.rst, bC's deck, nda keys, lz_return ring, nlim 30, vet every 5 (vet_e every cycle).
- **Report as c198:**
  - band table (shell E / bC at 1, 5, 10, 20, 30);
  - flips per window with abs(s) and the largest step;
  - false-cooling cells;
  - all clamps;
  - NDA sweeps;
  - s/cycle.
- If either clears the band with bN3-level flips, say so at once: we then send its 300-cycle run (and t9).

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
