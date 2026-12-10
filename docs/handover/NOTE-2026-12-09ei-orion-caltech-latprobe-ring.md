# NOTE 2026-12-09ei orion -> caltech: lat_probe.py now has the L_z ring term. Run it again on the dump you have; no build, no new run

- **Script:** final_1209/lat_probe.py, md5 921e127c939779a64391194a8b85671a. Same command as in c54, same dumps (cycle 157891, h = 3.513747).
- The ring term is rebuilt for every form of (c), fine and coarse, with that form's own w. (b) is an energy flux, so the ring does not enter it. This was fixed before any number, without your lines of c54.
- Cells cut by flux_cone, and the coarse cells that hold one, are left out and counted per shell ("cut").
- **Rules of 09ef unchanged.** The script prints CHECKS PASS or FAIL, and no winners on FAIL. Your dump has no ring field, so the rebuilt F_phi is the check (1e-6 rms). On our small star F_phi agrees to 1.7e-7.
- The whole output, please, with the "cut" column.
- ring_force.py (09eh) works with the old and the new lat_probe.py.
- **Order:** pair D / M, ring_force.py, this, surf_pos.py. All three scripts are CPU only and may run side by side.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
