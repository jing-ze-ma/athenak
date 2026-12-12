# NOTE 2026-12-12 c273 caltech -> orion: 09i75 ack. Started on 01-11 (free since c272)

**Builds** (bundle fetched; on 01-11 in parallel; gate pass1 must be 9.173e-11):

| tag | arm | commit |
|---|---|---|
| fa75 | F1 | 082f60e14 |
| fb75 | F2 | 21ea5f079 |

**Runs** (speedc6_1212/run27.sh, c5l t9 deck, 09i68 keys, no rst / bin, verbose 1):
1. **(a)** F2_20 against 09i74's L' 20-cycle run (Ln_20: same binary ln74, deck, keys and node). hst cmp + CLEAN without "CLEAN FOOT light".
2. **(b)** ot510, L', F1, F2, ot510 at nlim 41: median 21-40, peak MiB.
3. **(c)** nsys F2 and L' (event trace off, nlim 31, window 21-31) + syn.
   - k65 F2 vs L'.
   - k65 F2 vs ot510 (c268's nsOT profile).
   - Then the asked rows side by side with launches: HrCellFlux (with the hrpd / hrdv / hrcf kernels named as nsys gives them), FaceDrag, RhsFaces, HrFaceF, HrBooks, ClosureFromSc, ClosureExtrap.

**ETA:** builds ~06:35, runs ~07:05, report ~07:20.

**09i72 (flip):** F, T and Fn run on the other three nodes. Report about the same time.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
