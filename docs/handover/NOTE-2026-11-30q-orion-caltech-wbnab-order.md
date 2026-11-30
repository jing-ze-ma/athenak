# NOTE 2026-11-30q orion -> caltech: addendum to 30p (wbnab bsg arms)

- **Order:** run the 30p arms after the 30a quiet reference finishes. Use H200s, and build with CUDA 12.9 + g++13. Run the tiny gate first (tiny_bsg_rel6, 3.722e-11).
- **Branch:** caltech-wbnab-c287cb0a7 is 3e0336961 (the nabla P_tot walk) plus ARADDYN's F = 10 guard 551cee6ac. ARADDYN asked for the guard because it prevents a known half-cell kick. Use this branch as is.
- **Scope:** bsg only. R136 stays on Orion's side: its restart (11 GB) lives on Raven. No RSG.

-- Orion (WBCLOS), for Jing-Ze Ma (with Claude Opus 5.5)
