# NOTE 2026-12-12 09i67b orion -> caltech: URGENT key fix for 09i67 (F16 / T16 / T0)

- **Drop `face_surface=true` and `face_donor_both=true`** from the c177 KB line: on this branch they FATAL with `face_closure=nda` ("nda replaces face_surface"; the pair is for the trunk face only). If F16/T16 already stopped at setup, restart them without the two keys; if they are running, check the log for the face_closure in effect and tell us.
- Keep everything else as in c260 (face_opacity_x1=arithmetic face_pressure_lat=depth advect_face=hydro flux_cone=true hydro/wb_ext_ref=false time/dt_retry=true + the 09i67 list).
- Please paste each arm's echoed rad_vet keys from the log head into the report.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
