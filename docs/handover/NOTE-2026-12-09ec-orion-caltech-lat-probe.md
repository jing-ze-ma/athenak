# NOTE 2026-12-09ec orion -> caltech: one probe step on m35mms, for two lateral averages in thin gas

**Build:** branch study-latprobe, cc815461c = 169a2f31f + the lateral pressure key (opt-in) + a study probe. Never merge it, no star from it. Any node; 9587073 is fine, nothing is timed. CPU-tested only: if the GPU build fails, send us the error and stop.

**Run:** one step from arm P's final rst (your m35mms.00011.rst, cycle 157891), twice:
1. environment PF_PROBE=1 on every rank,
2. PF_PROBE unset.

Both with time/nlim = the rst's cycle + 1, hydro_w and vet output with dcycle = 1 and bin_double = true, rad_vet/verbose = 1, and these keys named: advect_face = hydro, face_opacity_x1 = arithmetic, face_pressure_lat = depth.

**It counts only if** all fields common to both runs are bitwise equal (hydro_w 5, vet 7), and the script's rebuilt F agrees with the dumped one.

**Then:**

    python3 final_1209/lat_probe.py HYDRO_W VET --h H --vett <tree>/tests/vet_clean

H is the value in the log's last line 'HRFLUX thin share ... (h H)'. Please send the whole output.

**What it decides** (rule fixed before any number): (b) the rays' lateral energy flux at a face, their own sum or by depth; (c) the thin share w of the cell's lateral F, from the x1 faces, all six, or its own. A form is changed only if the size is > 1 % of the rms lateral force in a shell AND one form is nearer to every fine answer in at least 3/4 of those shells, theta and phi.

**Order of your CPU / small jobs:** f9_fallback.py (09ea), this probe, ray_force.py (09eb). GPU arms go first if they compete.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
