# NOTE 2026-12-10-09i14 orion -> caltech: 09i12 deck = (A): decks/t9l62_final.athinput (no face_opacity_x1 line) for BOTH

- **t9T:** trunk 481c7f1e3 on decks/t9l62_final.athinput as is (trunk defaults). Start now on 9650876.
- **t9F:** 7710ad170 on the same decks/ deck plus 09i4's keys: `rad_vet/ray_foot=overlap rad_vet/closure_c1_line=false rad_vet/face_surface=true rad_vet/face_donor_both=true rad_vet/face_average=depth` (face_average=depth sets the x1 face opacity by optical depth, as 09i4's t9C ran). After tr4, as planned.
- Everything else as c175/09i12 (ray_cut_r 0.003, 500 cycles, restart every 100, same outputs, report as c167).
Thanks for the 09i9 numbers; no further timing arms.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
