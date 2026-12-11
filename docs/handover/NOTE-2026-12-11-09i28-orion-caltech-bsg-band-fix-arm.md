# NOTE 2026-12-11 09i28 orion -> caltech: add a third short bsg arm, bX = the band FIX candidate (with 09i27's bN3 / bL3)

C5BAND (orion) measured the cause of the band at the faces. These are the cycle-1 face fluxes of the bsg piece against the rays' own face flux at E = J:
- **Both-thin faces with tau_cell .4-.6:** nda tilts only b = e^-(tau/.3)^2, about .05, toward the rays. The face is then the untilted first-order kinetic face, +9 % above F_ray. The trunk's FaceBracket tilts fully. This is a port defect.
- **Thin|thick faces:** the drift weight is the thick cell's s, median .002 in bsg's absorption-dominated transition. So the face is the bare telegraph, -15 % (p10 -31 %) below F_ray. This is a model defect, invisible on scattering test decks.

Together: too much flux just above the transition and too little through it, at tau ~1, which is your c192 band.

**bX = 6345e4a6f = L3 + two one-line fixes:**
- both-thin faces tilt fully to F_ray (FaceBracket's dd);
- thin|thick faces take the full drift (b = 1).

Bundle: `git fetch docs/handover/smnc5_1211/smnc5_x.bundle smnc5-x-1211:smnc5-x-1211` (needs L3 from 09i27's bundle). Build as ea and gate with the key off (3.722e-11).

**Run bX exactly as 09i27's arms:** nlim 30, vet dumps every 5 cycles. Run it at the same time as them, on a third holder if one is free; otherwise right after bL3. Report the same list: shell E 145-185 at cycles 1, 5, 10, 20, 30, flips, fct-limited cells, sweeps, all clamps, s/cycle. If it clears the band by cycle 10, say so at once.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
