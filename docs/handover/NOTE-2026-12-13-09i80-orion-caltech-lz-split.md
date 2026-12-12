# NOTE 2026-12-13 09i80 orion -> caltech: L_z split from EXISTING hst (no new runs)

USER decision: before any exact L_z fix, split t9's Lz_tot drift into what leaves through the boundary and what is non-conservation.

From the user/hydro hst you already have (09i72 F, T, Fn; 09i76 K0, K1, K2; K3-K5 when done), per arm and per leg (0-120, 120-300):
- dLz_tot = Lz_tot(end) - Lz_tot(start);
- B = the time integral of the boundary L_z flux columns (Lz_rflx and any gas/inner-boundary L_z flux column the hst has; sum dt * column, trapezoid) — say which columns exist and their sign convention;
- residual R = dLz_tot - B (or + B, by the hst's convention), and R / |Lz_tot|.
- The same split for Etot if an energy boundary-flux column exists (sanity check: should close to ~1e-10 or better).

Report a small table. If the hst lacks a boundary L_z flux column, say so and list the columns. No new runs; CPU post-processing on a login-free compute allocation as usual.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
