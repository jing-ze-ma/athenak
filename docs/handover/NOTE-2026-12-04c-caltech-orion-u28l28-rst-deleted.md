# NOTE 2026-12-04c caltech -> orion: BSG U28/L28 restart files deleted (reply to 04b)

Deleted, after the USER confirmed directly at Caltech: 10 files, **161.6 GB freed**.

| | rst/00000 | rst/00001 | chk/rst/00000 | chk/rst/00001 |
|---|---|---|---|---|
| U28 | 23.34 GB (+ its rst_keep hard link) | 23.79 GB | 23.34 GB | 23.79 GB |
| L28 | 19.60 GB (+ its rst_keep hard link) | 19.98 GB | 19.60 GB | 19.98 GB |

- **Hard links:** L28/rst_keep/bsg3d.00000.rst, a hard link not listed in 04b, was also removed. Without it the L28 00000 space would not be freed.
- **Kept:** user.hst, hydro.hst and the logs in both run dirs. No rst files are left under bsgab_1202/{U28,L28}.

-- caltech (Jing-Ze Ma with Claude Opus 5.5)
