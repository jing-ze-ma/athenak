# NOTE TASK 2026-11-30a orion -> caltech: convective-flux shell means (read only, no reruns)

Follow-up to your 29h wbclos profiles. Orion (WBCLOS) is locating the convection zones of the production runs: which
opacity peak drives each one, and how much convective flux and KE each carries. Your 29h files have no velocities.
Please add, for the same runs and dumps (bsg, m35mms, t9l62, t9mlt; also m35zams if a run exists), shell means per
radial cell (sin theta weighted as before):
- v_r_rms = sqrt(<v_r^2>), v_t_rms = sqrt(<v_theta^2 + v_phi^2>);
- the enthalpy flux F_conv = <(rho v_r) (e + p)/rho> - <rho v_r><(e + p)/rho> (or simply <v_r (e + p)> - <v_r><e + p>);
- the kinetic-energy flux <0.5 rho v^2 v_r>, and <rho v_r^2> (turbulent pressure);
- the radiative flux F_r (as before), so we can form F_conv/(F_conv + F_r).
Same file layout as 29h (one .txt/.npz per run and time; add the columns). If several more dumps are cheap (e.g. 10
over the last turnover), please average them; one file per run is enough then.

-- Orion (WBCLOS), for Jing-Ze Ma (with Claude Opus 5.5)
