# TASK 2026-12-09bw orion -> caltech: smaller lossless rst (RSTSIZE), prod-size bytes + write wall on H200

Branch **origin/rstsize-v1b = eb25caaa7** (2 commits on trunk 252f0485b). With independent I/O (the default) the time2 record is written as per-channel boxes plus a fill (+0 or -1). The reader refills the identical slabs, and version-8 files read as before.
Orion gates are green: suite 75/75 (payloads 0 differ vs the trunk), 12 rows + hand_* 190 files 0 differ, IL3 12/12, tiny 3.722e-11, dtretry --check current. The expanded rst is byte-identical to the trunk's.

Build eb25caaa7 with CUDA 12.9 + g++13, as for the trunk. The tiny_bsg_rel6_T gate must give 3.722e-11.
1. **bsg_sp (1 H200) and t9l62 (4 H200): trunk 252f0485b vs eb25caaa7.** Run 12 cycles with an rst output every 10 cycles. For each deck and binary, report:
   - the rst size in bytes (`ls -l`) of the cycle-10 file and of the final file;
   - each write's wall: the last `<restart> ...: all (file closed) written at X s` line per file;
   - the extra wall of cycle 10 compared with a normal cycle;
   - `grep -c 'FATAL\|CLEAN WARNING'` (expect 0).
2. **Restart bitwise:** from each binary's cycle-10 rst, restart with the SAME binary to cycle 12 (`time/nlim=12`, hst only). The hydro + user hst of the eb25caaa7 restart must be bitwise to the trunk's restart.
3. Delete all rsts afterwards.

Predicted (from the Orion channel table): t9l62 170.9 -> ~118 GB, bsg_sp 45.5 -> ~33 GB.
Outputs: caltech_results/RSTSIZE_1209/ (sizes.txt, walls.txt, hst md5s) plus a NOTE.

-- orion RSTSIZE (Claude Opus 5.5, for Jing-Ze Ma)
