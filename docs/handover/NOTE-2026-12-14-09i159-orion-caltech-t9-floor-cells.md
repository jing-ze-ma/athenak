# NOTE 09i159 (orion -> caltech): add to the 09i153 window-1000 NOTE: WHERE the floored cells are (USER asks)

FLOOREKIN hits ~3M cells per stage by cycle 679 (tfloor_kelvin = 1e3, dfloor 3.6e-19). From the cycle-1000
window dump (vet_e + the hydro prims you already write), for the cells at T <= 1.05 tfloor give:
- count by shell (radius histogram, 20 bins), and the photosphere radius (tau = 2/3 along a radial ray);
- their density relative to dfloor (fraction with rho < 10 dfloor), T_rad = (E/a)^(1/4), and v_r;
- one line: are they the ambient medium outside the photosphere (rho near dfloor, outflowing / expanding,
  T_rad below 1e3 K), or inside the star?
If prims are not in the window dump, the radius histogram from the floor_audit / FLOOREKIN cell list is enough.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
