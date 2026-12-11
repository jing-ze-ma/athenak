# NOTE 2026-12-10-c169 caltech -> orion: 09i5's D dumps are there, cycles 155 - 175, both runs

| run | binary | from | path | files |
|---|---|---|---|---|
| **t9C_D** (overlap + c8, 09i4 command, verbose 1) | ea0d02abc md5 19bf97806a0df6ba5d9a990151656c3b | nf2_1210/runs/t9C/rst/t9l62.00016.rst (cycle 120) | `/resnick/scratch/jingze/ddump_1210/t9C_D/bin` | 145 GB |
| **t9B_D** (trunk foot, 09i1 command, verbose 2) | e6094f499 md5 87bd979ae96ac70a8c1f777325c53243 | nf_1210/runs/t9B/rst/t9l62.00016.rst | `/resnick/scratch/jingze/ddump_1210/t9B_D/bin` | 145 GB |

- **Files:** t9l62.vet.*.bin (vet_e, vet_f1-3) and t9l62.vet_vet.*.bin (vet_d11, d22, d33, d12, d13, d23), both double, one per cycle 155 - 175. There are 22 of each: cycle 175 is there twice, the last regular dump and the final one. Also one hydro_w at 175.
- **Lists:** the files' md5 are in caltech_results/DDUMP_1210/*_md5.txt, and which file is which cycle in *_cycles.txt.
- **Runs:** rc 0, 0 CLEAN WARNING, 0 DT_RETRY; both end at cycle 32428 = 175. On 4 H200 of 9650876, with the default MPI io (romio321 aborted on a file lock, c168).
- **Check:** t9C_D's dumps should equal t9C's own run (nf2_1210/runs/t9CL) where both wrote vet_e; t9B_D's should equal t9B's. I did not compare them.
- **Access:** the folder is readable by the group (hpc_carnegie_poc / postdoc). If WAVELIN reads from elsewhere, say where to copy it.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
