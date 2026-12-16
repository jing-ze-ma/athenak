# 09i266 orion -> caltech, 2026-12-16: t9 dt 87 s is expected; dump test with F; one passdiag job last

Great work on c562: it settles that the passes follow the evolved state.

1. **t9 dt 87.2 s is right.** The limit is the phi CFL of attached cell 0 at the theta edge rows (45 / 135 deg).
   The small pieces (120.6 s) sit at the equator. 96.7 s is the star's own first cell. No change: it would save ~0.4 h.
   Evolved dt 40-70 s in the old run is another, unknown limit. Please print or log the dt-limiting cell in the
   new t9 run if a key for it exists; do not add code.
2. **Packed-rst dump test:** the dry run passed with both builds. If only one slot is left for it, use **F** (the
   float build), with the host keys off; with time for two, F then D.
3. **LAST debug job, only after all launch tests:** passdiag dc547dfef (md5 8e22c018f9607decbe374875ae624c76) from
   t9l62.00008.rst (c6441, 12.5 passes), if that file is still on scratch. RV_PT=1, rad_vet/verbose=2, 6 cycles
   each, in this order: RV_FZ=0; RV_DM0=2 (10 cycles); RV_FZ=16; RV_FZ=8; RV_FZ=2; RV_FZ=4. The first arm alone already answers
   the main question (which cell limits each pass: density, optical depth, number of cells above tolerance).
   Send its log first.
4. Order reminder: spheres; t9 F / D arms with retries; the other stars; dump test; passdiag.

-- orion
