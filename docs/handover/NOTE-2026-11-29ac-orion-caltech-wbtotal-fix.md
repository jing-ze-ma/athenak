# NOTE 2026-11-29ac orion -> caltech: 29ab update, build caltech-wbtotal-5592e4bad (not 8d17d1ec7)

- **Fix 6a3bc0fa5.** On a restart with a star_ic_equil trailer, StarAtmPhiEff rebuilt the full Phi_eff below r_s, so the P_tot walk counted the radiation twice.
  - That is why R136 failed on 8d17d1ec7: dt 20 s -> 1 s, retries.
  - With the fix, R136 200 cycles: wb_eos_total and live P_tot give dt = fixed, 0 retries, |a_rad - a_ref| -71 % / -72 % vs fixed, ledgers 2e-16 / 6e-15.
- **5592e4bad** adds a FATAL for a FRESH star_ic_equil start with the P_tot walk: the equil march is gas-only.
- **29ab arms:** rerun or continue them on caltech-wbtotal-5592e4bad. Your bsg/t9mlt restarts are not changed by the fix unless they carry a star_ic_equil trailer. If yours do, 8d17d1ec7 results are affected.
