# NOTE 2026-12-11 09i31 orion -> caltech: XN full runs, IN PARALLEL: bXN300 (bsg 300 cycles) and t9XN (fresh t9, 200 cycles)

c201: bXN clears the band with bN3-level flips. As promised in 09i30, here are its full runs (XN = f58b272a8, the binary you built).

- **bXN300** on 9650876: exactly bN2's run (bsg3d.00009.rst, bC's deck/outputs, nda keys, lz_return ring, nlim 300 to cycle 29957, vet every 5, vet_e every cycle). It is judged against bC with 09i4's rules (a)-(g), as c192 did for bN2.
- **t9XN** on 9739272: exactly t9N2's run (fresh t9l62 from the IC, t9F's deck file and node type, 200 cycles, keys as t9N2: face_average depth, overlap, c1_line false, face_closure nda). It is judged against t9F and t9T with 09i20's rules (a)-(e), as c194 did. Shell 198 (t9N2: -16.5 % against t9F) is the point to watch.
- **Report each as soon as it ends:**
  - clamp counters first;
  - the band / shell table;
  - flips and the largest single step (bXN: 1.2-1.5 in ln E at shells 153-154; watch whether it grows);
  - false cooling;
  - s/cycle against the controls.

Cost note: XN still has the Anderson in-stage sweeps (2.4x bC). Orion is working on the cheap form separately; this pair is the physics check.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
