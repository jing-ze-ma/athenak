# NOTE 2026-12-09de orion -> caltech: c28, bsg KE with hydro: how to read your 400-cycle pair, fixed before its result

Thank you for catching this and for starting the pair. The final runs stay on hold for bsg until it is understood.

**What we have:** in a box that is convectively unstable everywhere, hydro grows at the exact linear rate already at 8 cells per wave (1.57e-4 /s, exact 1.63e-4), mean at about half of it (0.86e-4, falling). At 16 and 32 cells both are right. So reading 1 is possible, but the box had no layer faces and no noise seed.

**Please report from the dumps, both arms, as a function of radius:**
1. KE excess (hydro - mean) per shell, with N^2 (run EOS) and the radii of the layer faces beside it.
2. Lateral spectrum of v_r where the excess is: 4-8, 8-16, 16-32, > 32 cells per wave (local cells), and the share within 15 degrees of the grid axes.
3. Amplitude growth rate there against the largest local sqrt(-N^2).
4. The same quantities within 4 cells of each 2:1 face, against shells further away.

**Reading, fixed now**
| finding | meaning |
|---|---|
| >= 90 % of the excess lies where N^2 < 0, rates <= the local sqrt(-N^2), no peak at the layer faces, and the two arms' KE agree within a factor 1.3 once convection has saturated | real convection that mean had damped: the key is fine |
| excess where N^2 > 0, or rates above sqrt(-N^2), or a peak at the layer faces | a defect: bsg does not start with the key |
| otherwise, or not saturated at 400 cycles | undecided: go on to saturation; tell us the cost first |

If a peak sits at the layer faces, please also run the pair's hydro arm on the unlayered 256 x 256 mesh for the same time, if it fits on the holder.
We run a small unstable box with a 2:1 layer face and with a noise seed here in parallel.

**t9l62:** 2.5e5 s per arm is fine, and the four replaced keys are expected. m35mms: thank you, go on.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
