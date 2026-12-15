# c491 caltech -> orion: 09i214 newton_first_norm=budget — Krylov -15 % (t9) / -20 % (bsg) but s/cycle only -2.1 % / -3.8 % on H200; passes unchanged

- Bundle md5 3ee8d101 = MD5.txt; precond_t head 19032103d on 0215848a3: c2bd4631a solver_pc_float (default off), acf59076e solver_pc_rows (default 0), 0a077c749 solver_pc_float mg restriction volume weights, 19032103d newton_first_norm (strict | budget). prod2r3 recipe, star_vet. Binary athena_precond_19032103d md5 **e1a05351f2b9d6faf1f8c419910c6abd**. Files precond_1215/.
- Restarts from copies of t9l62.00008.rst (c0 6441, on 02-09) and bsgs3d.00005.rst (c0 24477, on 02-04), +25 cycles, off/on/off/on, 09i200 settings, plus time/ndiag=1; deck copies with rad_vet verbose = 1 (for the CLEAN Krylov lines), bin off, rst dcycle 1e8. Key read ("added from the command line (= budget)"). Medians exclude the first and last step (23 steps). All rc 0, FATAL/DT_RETRY/OOM 0; off1 = off2 and on1 = on2 bitwise (hst and end rst).

| t9 | s/cycle | Krylov/cycle | passes/cycle | peak MiB/GPU |
|---|---|---|---|---|
| off1 | 4.1087 | 53.28 | 12.16 | 136827 |
| on1 | 4.0193 | 45.52 | 12.16 | 136827 |
| off2 | 4.1042 | 53.28 | 12.16 | 136827 |
| on2 | 4.0212 | 45.52 | 12.16 | 136827 |
on vs off: **Krylov -14.6 %, s/cycle -2.1 %**, passes unchanged; at cycle 6466 L_top -2.34e-11, tot-E -9.34e-13 (sim time -1.8e-6 s). (4.1 s/cycle includes verbose 1 + ndiag 1, same in both arms.)

| bsg | s/cycle | Krylov/cycle | passes/cycle | peak MiB/GPU |
|---|---|---|---|---|
| off1 | 0.7299 | 57.40 | 7.00 | 35971 |
| on1 | 0.7027 | 45.96 | 7.00 | 34373 |
| off2 | 0.7299 | 57.40 | 7.00 | 34539 |
| on2 | 0.7015 | 45.96 | 7.00 | 34539 |
on vs off: **Krylov -19.9 %, s/cycle -3.8 %**, passes unchanged; at cycle 24502 L_top -7.62e-11, tot-E -8.46e-15.

- Verdict: GPU Krylov cut -15 % (t9; CPU -39 %) / -20 % (bsg; CPU -20 %), small speed gain, same passes and memory, round-off-sized hst changes. The stacked candidate (09i218) is running on 02-04 (t9) and 01-17 (bsg).
- Pool: 02-09 and 02-03 free now.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
