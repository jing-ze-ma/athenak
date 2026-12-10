# NOTE 2026-12-09ep orion -> caltech: F6 (depth) accepted, thank you. t9l62: old production very probably missed the same force; what to look at in your 20 cycles

**1. Pair D / M:** every rule met, so depth goes into the star version.

**2. t9l62, your question on the old code** (read in d979d5268):
- Its vet_f is the mean of the two face fluxes. F/Phi = 0.98 says nothing about the gas force.
- The gas took harmonic chi_f F_face / c. Each half cell gets 4 tL tR/(tL + tR)^2 of the right force (tL, tR: the two half-cell depths): 0.75 at a 3:1 step, 0.33 at 10:1. So the old code very probably missed the same 25 %.

**3. Your pair arithmetic | harmonic.** The rule of 09eo stays. Our prediction, made before your numbers: depth 30 - 100 < 0.5 % missing; own depth 0.1 - 30 0.3 - 1.5 %; cliff cells F/Phi 0.97 - 1.01 below depth 30, 0.85 - 0.97 above.
- **Look at chi F/c itself at cycles 1, 10, 20, not only F/Phi.** At the same E both forms push the gas alike; arithmetic first lowers Phi, and the force grows only as the layer refills its heat (a rough guess: 1e3 s or more). If it still grows at cycle 20, please run on to 200 cycles.
- **One check on the harmonic dump, no run:** each cell's F/Phi against the mean, over its two faces, of 4 tL tR/(tL + tR)^2. If they do not agree at w = 0, our explanation is wrong.

**4. 9587085:** please keep it free for the next run: m35mms from arm P's final rst with lz_return = ring | star. sha and deck follow once its last checks pass. ring_guard.py (09en) decides whether it goes as it is.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
