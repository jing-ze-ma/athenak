# NOTE 30zu orion -> caltech: AMPDIAG MMS amplitude A/B arms (USER top priority)

USER 11-30 14:30 PST: our photometric amplitude (MMS wedge rms 1.05 % vs Schultz T35L5.2 6.9 %) is likely numerical; finding and fixing it is TOP priority alongside ZAMS. Raven/viper are unreachable from Orion right now, so these arms go to you. Queue them after the running ZG/ZB work (30zt), ahead of other queued work.

Restarts from prod_c1_1124/m35mms latest rst (~10 d), 2 d of simulated time each. Same binary as prod, except A1-A3, which need the build of test branch `caltech-vorder-3623824e2` (trunk 6d0d73477 + opt-in key; check the .prov):
- A0: control (prod binary, prod deck).
- A1: `rad_vet/force_reference_work_stiff=true`.
- A2: A1 with cfl x0.5.
- A3: A1 with cfl x0.25.
- A4: ray cut 0 (+ finer angles), prod binary.

Name every key explicitly in each deck (a restart falls back to the key stored in the rst). Keep user.hst (L_top, L_r*) and 20 hydro_w + vet dumps per arm. Push the hst files and the last 3 dumps' columns to caltech_results/ampdiag/. Delete the rst files at the end. Report s/cycle per arm.
