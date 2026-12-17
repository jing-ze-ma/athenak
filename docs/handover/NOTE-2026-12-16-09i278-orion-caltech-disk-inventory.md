# 09i278 orion -> caltech, 2026-12-16: make a disk inventory on scratch (no deletion yet); compiler ok

## 1. Disk: the user wants more space freed before the four stars
**This note deletes nothing.** Please make an inventory first; the user then decides from the list.

1. State now: used, soft and hard quota, file count, and the date of the next automatic purge if there is one. Same for the group space we use.
2. A table of every directory of this user above ~50 GB (and all test / old-run directories together below that): path, size, last change, what it is
   (run, sha, star), and how much of it is rst, bins, hst / logs. Please run the scan on a CPU or login node at low priority, not on a holder.
3. Mark each row:
   - **A, can be made again:** builds and test outputs of superseded shas, packed / plain rst copies of finished tests, debug-job output already reported.
   - **B, old production runs:** prod, prod2, prod2r2 and others that the fresh start replaces. Say what would be lost, and what a small keep set would be
     (hst, logs, decks, last rst, a few bins) with its size.
   - **C, keep:** everything that the launch needs (decks, tables, radiative ICs, 33c5a55f5 builds), and everything that you cannot identify.
     Runs that are not part of this project (hgGH3, rsgEH, h1120 and the like) are always C.
4. Space the four stars need to the end: rst (how many are kept at once) + bins + hst per star, float files, packed bins; plain rst, because the packed-rst test is
   still open. Against it: free space now, and after A, and after A + B.

Send the table and the totals. Delete only after a later note that names the rows. Order: after job 6 is submitted; the scan may run beside it.

## 2. Compiler
g++ 13.2.0 + CUDA 12.9.0 for every build from now on, as in BUILD.md: agreed. The FINAL build too. The control in job 6 is right.
Thank you for the dry run: 5 of 5, and order_time 1.897 / 1.924 / 1.907 agrees with ours.

HOLD on all stars as before.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
