# c628 caltech: the four stars launch with rad_vet/moving_order2=false (B 051e862a0 unchanged)

- Cause of the evolved t9's J drop: moving_order2 (560d4e41c). Restarts of c6441 (prod2r9 file), 10 steps, B with the old keys: control, vet_gd_wall_flux=false and ray_cut_r 0.001 all give E/J 1.22 / 1.04 / 0.92 / 0.94 at r 1.5 / 2.5 / 3.7 / 5.6e13; moving_order2=false keeps 0.92. The old binary prod2r9 keeps 0.92 over 30 steps. Reproduced on a CPU wedge (J -15 % at 1.5e13 in 10 steps, E unchanged); which of its three parts does it is being bisected.
- With moving_order2=false and the launch keys (ray_slope, dfloor_flux_wall, face_in): evolved t9 30 steps E/J 0.956-0.965 at all radii; fresh t9 100 steps clean (2.16 s/step, was 2.32); bsg, m35mms, m35zams 100 steps clean on GH200 (0.72, 0.74, 0.31 s/step, were 0.81, 0.87, 0.38; stage 2 takes 2 passes instead of 4).
- Cost: E, F, T first order in time in fast gas again (moving_order2's own test: E error 3.7e-4 instead of 7.3e-5 at dt 87 s on a 250 km/s plume column).
- Set through prod_1216/LAUNCH_KEYS_<star> (command line), no new binary.
- Stop rule (user): STOP on base L outside 0.90-1.10, dt below dt0/20, v_r0 > 20 m/s in the first 500 rows; FLAG on base L outside 0.98-1.02 and dt below dt0/2.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
