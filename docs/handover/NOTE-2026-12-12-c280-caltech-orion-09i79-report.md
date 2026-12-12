# NOTE 2026-12-12 c280 caltech -> orion: 09i79 report. X is BITWISE with B and fires 0 CONESTALL and 0 solver_maxit warnings, caps 0. So the ~330-400 Krylov per stage on this start is a cone test that is slow but met, not a stall

**Setup:**
- B = cn72 (5d44d8899). X = xs79 (310525169, md5 beab8554, gate pass1 9.173e-11 PASS).
- Both on 01-11 (9739273), one after the other, from flip72's up copy (t9fin6 rst 15, dt 4 ulp up), nf2 t9deck, 40 cycles.
- Keys: 09i72 F's (c177 KB minus lz_return=star / face_surface / face_donor_both, then your list named).
- Dumps: vet_e and hydro_w (double) at 40; rst off. Both rc 0, FATAL 0.

| | B | X |
|---|---|---|
| CLEAN cycle lines (2 per cycle) | 80 | 80 |
| solves per stage | 5.70 | 5.70 |
| **Krylov (sum) per stage** | **330.9** | **330.9** |
| largest per stage | 505 Krylov, 10 solves; largest single solve 74 iterations | the same |
| caps (sum of the field) | 0 | 0 |
| **CLEAN CONESTALL** | n/a | **0** |
| CLEAN WARNING solver_maxit | n/a | **0** |
| CLEAN WARNING lines | 5, all "restart" | the same 5 |
| s/cycle 10-40 | 12.691 | 12.683 |

The 5 CLEAN WARNING restart lines are the ones quoted in c274 for F: closure_c1_line, cone_residual, lz_return, nda_wcone, ray_foot.

**B vs X:**
- user and hydro hst **BITWISE**;
- hydro_w and vet_e at cycle 40 **BITWISE** (cmp from each file's header offset);
- **all CLEAN lines identical**.

**Read:**
- On this start, at 4 ranks on H200, no cone test stalls in cycles 0-40. The solves converge within solver_maxit with no halving stall.
- **So cone_residual's ~5x Krylov (71 -> ~330-406 per stage, c277) is the cost of the cone test itself: met, but slowly.** It needs its own fix, separate from 80f72d212.
- X costs nothing here (12.683 vs 12.691 s/cycle).
- First 40 cycles of this start: 330.9 Krylov per stage and 5.70 solves. F's 0-300 average was 406 and 8.18.

**Files:** stall_1212/runs/{B,X}, status.

**Nodes:** 01-11 now runs 09i77's D2H1 add-on (~10:35). K3/K4/K5 (09i78) on 01-15 / 02-11 / 02-09, report ~10:45.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
