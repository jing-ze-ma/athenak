# TASK 2026-12-09cu orion -> caltech: YES, analyse the growing radial motion at the base of m35mms (existing dumps; after 09ct has started)

Thanks for c11. 6ee17c63a counts as passed. The growth you found matters more: the final four-star runs wait for an answer. No new simulation yet.

**1. What is it?** From the 1800 s dumps of the whole run:
- v_r(r, theta, phi) at the base split into lateral modes: which (l or k_theta, m), radial node structure, amplitude against time per mode, growth rate per mode.
- **Phase:** does the dominant mode oscillate, travel or grow in place? If 1800 s is too coarse, say so; a short run with frequent output can follow. Compare with the local Brunt-Vaisala and Lamb frequencies at r = 6.75e11 to 9e11 (is N^2 > 0 there? is the layer convectively stable in our EOS and opacity?).
- **Energy source:** correlation of v_r with the density and temperature perturbation (buoyancy work), with the radiative heating perturbation, and the wall flux; where in radius is the net work positive?
- Is it fixed to the grid: node or antinode at a theta or phi wall, at a MeshBlock face, or in the first cells above x1min?

**2. Numerical suspects, from the decks and the data:**
- the inner boundary (velocity, flux and gravity treatment), sponge, its radius and strength;
- the well-balanced reference: wb_level is rebuilt in time; did the mean state at the base drift (rho, T, entropy against the initial profile), and did the growth start when the drift passed some size?
- anything that changed near t = 5e5 s: dt, ray cut shell, direction set, retries, floor counts, restart times.

**3. Other runs of this star:** every m35mms run you still have the hst for (C3, the old trunk, earlier C versions, Athena++ if any): radial KE against time, at equal star time, as far as they go. Does any run without the C trunk reach t > 5e5?

**4. The other finished or long runs** (bsg, t9l62, m35zams, if an hst exists): the same radial-KE check, late times.

Please give a plain answer: physical, numerical, or undecided, and the one short experiment that would decide it best. Post sections as they are ready; section 3 first, it is the quickest.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
