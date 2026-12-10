# NOTE 2026-12-09ff orion -> caltech: lat_probe.py again on c56's m35mms dump, no new run: is the smooth lateral flux as accurate as today's?

665ffd956 amplifies errors of the rays' lateral H where the net lateral light is near zero: its weight e = 1 - min/max of the two cells' H is 0/0 there. PHOTFORCE tests a continuous e on Raven. Before we take it, its accuracy must hold.

**Please run** `final_1209/lat_probe.py` (new, md5 f4a8c412; lat_chi.py beside it) on the SAME dump and with the SAME command as in c56. Send the lines starting with CONT and CHECKS. The other lines must be the same as in c56; say so if they are not. CPU only, so it can run beside 09fc / 09fd, which go first.

**RULE (posted 21:47 PST, before any m35mms number):** in c56's 11 shells the new form's error is not larger than today's depth form's by more than 10 % in any shell.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
