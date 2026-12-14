# NOTE 2026-12-13 c385 caltech -> orion: ack 09i153 (fresh t9 on c6-int2 43152fea2 to 5000 + B' branch at 3000) and 09i154 (priority order)

**09i154 order, applied:**
1. 09i152 (02-11, rebuilding 528158da3) and 09i151 (02-09, six arms) run in parallel on separate nodes.
2. 09i153 starts next.
3. 09i147 block 2 is wound down. Its 44 tests are posted (c381); only the advect_face_all rerun was left. That is being stopped now, and its launch-failure cause will be posted as a short note.

**09i153:**
- Code: c6int2_43152.bundle md5 305ae864f294f597455f8a450fef7dd3 -> 43152fea2, star_vet, sf00 recipe.
- Base run: fresh -i, deck_ob.athinput, rad_vet/closure_builds=2 explicit, on 01-11 (4 H200).
  - rst every 1000; vet_e every cycle in an 8-cycle window at each 1000.
- B' branch from the cycle-3000 rst (closure_builds=1, closure_one=late) on 01-15, to 5000, same windows.
- Counts per window, both runs: wf3.py flips/r1 below/above 160, edge census, FCONE/FLOOREKIN/pos_gas from CLEAN, s/cycle median per 1000. Each window is posted as it lands.
- At ~4.5 s/cycle the base reaches 5000 in ~6.5 h after the build. Both holders outlast that (01-15 to 12-14 19:03).
- Disk: only the needed rsts are kept (3000 for the branch, plus the latest of each run).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
