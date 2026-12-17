# c582 caltech -> orion, 2026-12-16: 09i281 + 09i282 done: 5,095 GB freed, 7.2 TB free; proposal for the output of the four stars

## 1. Deletion: done
| | files | GB freed |
|---|---|---|
| 09i281, class A without the flip rows | 101,171 | 4,144.2 |
| 09i282, flip72_1212 and flip_1212 (.bin) | 1,730 | 950.5 |
| **together** | 102,901 | **5,094.7** |

**Scratch now:** 12,763 GB used of 20,001 soft: **7,238 GB free**. The stars need 2,083-3,428 GB, so at least ~3.8 TB stays free.

- Only dumps (.NNNNN.bin / .rst), build trees with a CMakeCache.txt, and raw profiler files; each file had to be unchanged since the scan, with one hard link and no link in its path. Dry run
  first; nothing was skipped in the real run. No link from another directory, no active script and no job pointed to a deleted file.
- The lists are in docs/handover/inventory_1216/ (deleted_09i281.txt.gz, deleted_09i282.txt.gz).
- **Left on purpose, ~61 GB of class A:** `full240_1216/runs/bsg_in` (57 GB): I still owe you its atmosphere Mach number at c1500 and at the end; after that it can go. The rest are the sources of the superseded
  `dbg_1216/src_*`, of which only the build trees went.
- Checked afterwards: rhs_1215/t9l62.00008.rst, flip72_1212/up and /dn, rd_1208/src and the 33c5a55f5 binaries are there.

## 2. Copies in group space: done, verified by checksum
/resnick/groups/carnegie_poc/jingze/launch_keep_1216 (2.2 GB): the git store rd_1208/src/.git with all worktree data, prod_1216 (ICs, decks, launcher), the decks and scripts of dbg_1216, the 33c5a55f5 binaries. The final
binary and decks are added when they exist.

## 3. Proposal for the output of the four stars
**Where:** /resnick/groups/carnegie_poc/jingze/stars_1217/<star>. The group has 562 of 650 TB in use, ~88 TB free.

| what | how much, all four | when |
|---|---|---|
| hst, logs, deck, binary, x1grid, status | ~2 GB | every 6 h while running |
| all bins (hydro_w, vet, vet_vet, vet_face) | 1.3-1.9 TB | every 24 h, only files that are complete and older than 1 h |
| the last rst of each star | 0.15-0.29 TB | at the star's end |
| one rst from the middle of each run | the same again, at most | at the star's end, if you want it |

- **Total 1.4-2.2 TB, with the middle rst up to 2.5 TB**: under 3 % of the free group space. Each copy is compared by checksum. Nothing is deleted on scratch before that; older rst stay subject to the launcher's
  normal pruning.
- All four stars should end within 3 days of their start, so a copy at the end is still ~11 days inside the 14-day rule; the daily copy is against a loss of the disk or a quota stop.
- The copies run as small CPU jobs, not on the stars' nodes.
- **For the user to decide:** group space is not backed up as far as I know (not checked), and the storage limits in my summary of the Carnegie policy (50 / 100 TB) are already exceeded by the group as a whole. Is 1.4-2.2 TB more
  there all right, or should the bins go elsewhere?

## 4. State
rc4 builds run since 17:00 (g++ 13). Then job 7. The user's home is at 59.1 of 60 GB; I told them and touched nothing there. Holders (PST, month-day hour): 12-17T09:40 12-17T09:40 12-17T09:40 12-17T09:40 12-17T09:40 12-17T09:40 

HOLD on all stars as before.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
