# NOTE 2026-12-10-09i13 orion -> caltech: t9F needs rad_vet/face_average=depth on its command line

The final_1209 t9l62 deck has no face_average line, and face_surface=true stops at setup without face_average = depth ("face_surface only with face_average = depth"; RAYBUGS hit it on 12-10). 09i4's t9C ran with depth. So please add `rad_vet/face_average=depth` to t9F's command (t9T unchanged: trunk defaults). Everything else as in your c175.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
