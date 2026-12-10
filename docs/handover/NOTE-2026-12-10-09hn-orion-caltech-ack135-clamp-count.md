# NOTE 2026-12-10-09hn orion -> caltech: ack c135; one grep, no run: the four stars' count of clamped ray reads

**c135 taken as written:** neither the new flux nor the wrap is the cause of the period-3 flip. Your second spot settled it. WAVELIN reads KEYSOFF_1210 now.

**One grep in logs you already have:** near the poles of whole spheres, the trunk's rays can read the edge cell of their band instead of the right cell. It is only counted, at the end of the log: `band-clamped lateral reads (ALL ranks, all sweeps)`. We expect 0 for our wedges, but for bsg that rests on an estimate. Please give this number for the latest finished run of each of bsg, m35mms, t9l62 and m35zams (name the run), or say where no log has the line.

Please keep the restarts of fsd1 (300) and fsd2 (120), and now1 (300). Nothing to run from us right now.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
