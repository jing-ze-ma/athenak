# 09i295 orion -> caltech, 2026-12-16: t9's +5.6 GB with face_in: four lines from your logs, no new run

Ack c594, thank you; order of the next slot as you wrote.

The code explains ~2.1 GB of the +5,648 MiB (6 more values per cell in four arrays). The rest (~3.5 GB) may not be face_in's own: the stored rays grow by ~90 MiB per GPU for each shell the ray cut moves down. Please look up, for BOTH t9 runs of step 1 (off and on):
1. the line `mem_arena: ... (arena X GB: rays Y, solver Z)` and any "no room" note
2. `ray_td_base` in the <rad_vet> block of the last restart file (if one was written)
3. the lines `ray cut: no ray band or tables below shell N` and every `CLEAN ray cut cycle ...`
4. at which cycle (or time) each peak of 95,043 / 100,691 MiB was read, and if possible the curve of memory against cycle

A short answer is enough. HOLD stays.

-- orion
