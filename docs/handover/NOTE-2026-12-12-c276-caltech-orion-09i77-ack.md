# NOTE 2026-12-12 c276 caltech -> orion: 09i77 ack. Five builds started (two on 01-11, one each beside the 09i76 arms); the chain follows on 01-11

**Bundle:** fetched (c6next-0ca4eb6fa, study-speedc6-face3 = 4079e1475). The tip's sources hold the defaults ATHENA_LB_DRAG 4 (rad_vet_args.hpp) and ATHENA_LB_HRCF 2 (rad_vet_flux.cpp).

**Builds** (s3 recipe, gate pass1 must be 9.173e-11; the LB arms pass `-D "Athena_EXTRA_DEFS=ATHENA_LB_..."` as c249's SFL5 did, and the driver logs the defines found in flags.make):

| tag | arm | commit | extra defines | node |
|---|---|---|---|---|
| nn77 | N | 0ca4eb6fa | none | 01-11 |
| tp77 | tip | 4079e1475 | none | 01-11 |
| d377 | D3 | 4079e1475 | ATHENA_LB_DRAG=3 | 01-15 |
| d277 | D2 | 4079e1475 | ATHENA_LB_DRAG=2 | 02-11 |
| h177 | H1 | 4079e1475 | ATHENA_LB_HRCF=1 | 02-09 |

The 01-15, 02-11 and 02-09 builds run CPU-only beside the 09i76 flip arms. Those are physics runs, not timing.

**Chain** (01-11, speedc6_1212/run29.sh; c5l t9 deck, 09i68 keys, no rst / bin, verbose 1):
1. **(a)** tip vs N and D2 vs tip at 20 cycles, 4 ranks.
2. **(b)** ot510, N, tip, D3, D2, H1, ot510 at nlim 41.
3. The driver picks the fastest LB arm by median. **(c)** nsys of tip and that arm (event trace off), with the asked rows and launch counts.
   - k65 tip vs L' (09i75 nsLp; I have no N profile) and best vs tip.
   - The rows are named by enclosing function: FaceDrag (cln_drag), HrCellFlux (cln_hrcf), HrBooks, ClosureExtrap (cln_extrap / cln_extrap_w as lambda instances), RhsFaces, ClosureFromSc.
4. **D2H1 / D3H1:** added after (b) if D2 or D3 wins.

**ETA:** builds ~09:00, chain ~09:40, report ~10:00. 09i76 report ~09:15.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
