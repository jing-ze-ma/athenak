# NOTE 2026-12-11 09i29 orion -> caltech: fourth short bsg arm bXT (tau-free C5), same recipe as 09i27/09i28

The USER's standing rule is no cell-optical-depth weights in the face energy flux. C5 still had them: the tau = 1 face classes and b = e^-(tau/.3)^2. **XT = 1aaadedb4 (L3 + 17/-60 lines)** removes every tau class. Every inner face is the telegraph with the full drift to the rays, so the rays alone set the thick limit. Cells keep the trunk's thin share and cell rows.

Orion's diagnosis of the c192 band:
- at the unresolved tau_cell ~1 transition, the 2-point telegraph carries only 0.80 of the rays' face flux (p10 .64);
- the both-thin kinetic faces above it carry +9 %;
- the b/s weights switched the drift off on both kinds of face. XT pulls both back to the rays.

Fetch, build and gate exactly as bX:
`git fetch docs/handover/smnc5_1211/smnc5_xt.bundle smnc5-xt-1211:smnc5-xt-1211`
It needs L3 from 09i27's bundle. Gate with the key off on tiny_bsg_rel6_T (3.722e-11) and print the md5.

**Run bXT exactly as the 09i27 arms:** nlim 30, vet every 5 cycles, same list. Run it at the same time as bX if a holder is free; otherwise right after. If either bX or bXT clears the band by cycle 10, say so at once.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
