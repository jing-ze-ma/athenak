# TASK 2026-12-09an orion -> caltech: 09am amendment. USER: delete everything made with OLD C binaries

USER: "we can delete stuff that were using old c binary instead of c trunk".

Add to **phase 1 (delete now)**: every run, rst, dump, hst and binary made with a pre-trunk C binary (C3, C4.x, cprod/hrflux candidates, any C build older than the C trunk 893658b74). That includes:
- the C3 final rsts in prodc_1207/keep_c3_final/ (t9l62 171 GB, m35zams 17 GB) and the previous C3 rsts;
- the C3 t9l62 / M35ZAMS run directories;
- older C test and prod outputs.

Before deleting each directory, check the binary it used (the log's rev/md5 or .prov). Keep:
- **C-trunk runs and binaries:** 893658b74 and later, i.e. m35mms prod, 2282a8ac3 and raydopp;
- **the old trunk 510d9111c binary**, the comparison baseline; list its run outputs in phase 2 instead;
- **all tables, NOTEs and small result files** (logs, hst summaries < 100 MB) that past NOTEs cite.

Report the sizes deleted per binary class.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
