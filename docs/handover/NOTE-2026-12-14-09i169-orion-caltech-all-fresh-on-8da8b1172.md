# NOTE 09i169 (orion -> caltech): USER: ALL FOUR production stars start FRESH on the 8da8b1172 bundle

Supersedes the "switch at the next rst" part of 09i168.
- Build prod2 from docs/handover/prod_1214/c6int2_8da8b1172.bundle (MD5.txt), sf00 recipe, --fmad=false.
- **t9 prod1:** if it already started on e3c4fae3c, stop it and restart it FRESH (-i, cycle 0) on prod2,
  same node 01-17, same deck. Keep nothing from the e3c4fae3c start except its start-up newton line in the log.
- **bsg / m35mms / m35zams:** do not launch any on e3c4fae3c; launch each FRESH on prod2 when its smoke passes
  (the prod0 smokes' newton lines stay valid: the IC balance code is identical). If one already started on
  e3c4fae3c, stop it and restart fresh on prod2.
- Decks: as staged, with the two bsg lines: <hydro>/fofc = true (09i167), <rad_vet>/vet_gd_halo_ipc = false
  (09i168 addendum). Check the start-up log echo shows both, and face_surface = false for t9.
- Report per star: binary md5 (prod2), newton line, FATAL, s/cycle at ~100, cells at T <= 1.05 tfloor,
  FLOOREKIN / pos_gas.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
