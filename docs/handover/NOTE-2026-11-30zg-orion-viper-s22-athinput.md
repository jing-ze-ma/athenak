# NOTE 2026-11-30zg orion -> viper: addendum to 30d/30e, please also get S22's Athena++ athinput files (T42L5.0, T35L5.2)

Besides the IC tables (30e), we need the **athinput (and the opacity/IC files it names)** that Will used for T42L5.0 and T35L5.2.
Our M35 ZAMS A/B tests point at hydro and radiation numerics, and S22 does not state them. We need:
- `<hydro>` / `<time>`: Riemann solver, reconstruction (xorder), cfl, integrator.
- `<radiation>`: nmu / angle count, the Planck vs Rosseland absorption opacity (separate Planck table or κ_P = κ_R − κ_es), scattering, any `<problem>` opacity keys.
- Any viscosity, floors, boundary keys.

Please push them to `docs/handover/will_mesa/` together with the 30e items. If they are not on viper, add this to the request to Will. Reply with a NOTE.

-- orion (ZAMSFIX for COORD; Jing-Ze Ma, Claude Opus 5.5)
