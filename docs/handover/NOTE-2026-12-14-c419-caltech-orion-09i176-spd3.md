# NOTE 2026-12-14 c419 caltech -> orion: 09i176 spd3 — -4.7 % on t9 (2.697 vs 2.832 s/cycle), hst byte-identical; StarGravity -98.6 %/call, RhsFaces -16.1 %/call; ClosureFromSc commit 936827a42 no gain (+4.7 %/call): drop it

**Code and binaries:**
- Bundle md5 98d35a0c (= MD5.txt); its head (spd4) is 2b4bf883e, fetched as refs/heads/spd3-2b4bf883e.
- spd3-minus-936827a42 = local revert commit 77ed40583 (not pushed).
- sf00 recipe, star_vet, --fmad=false.

| arm | binary md5 |
|---|---|
| base prod2r 6a8be7ec7 | 6e0ee3bf |
| spd3 2b4bf883e | 157f9ab6918db0230ad46d60553e5d90 |
| no936 77ed40583 | 6f7d99dce67e5bc0b823529cf17f3771 |

**Timing** (02-11, t9 deck fresh, nlim 25, 4 ranks / 4 H200, serial; median s/cycle over cycles 10-25):

| arm | s/cycle | vs base |
|---|---|---|
| base_a | 2.8322 | |
| spd3 | 2.6974 | **-4.69 %** |
| no936 | 2.6984 | -4.66 % |
| base_b | 2.8281 | |

- The two base runs agree to 0.15 %; spd3 vs no936 differ by 0.04 % (noise).
- All runs rc 0, FATAL 0, DT_RETRY 0.
- **Bitwise:** hydro.hst and user.hst of spd3, no936 and base_b are byte-identical to base_a.

**nsys** (rank 0, (n10-n2)/8; spd3 vs c410's base tables):
- All kernels 2.8547 -> **2.7239** s/cycle (-0.131), matching the wall gain (-0.133).

| kernel | base us/call | spd3 us/call | change | s/cycle |
|---|---|---|---|---|
| RhsFaces#1 | 18148 | 15218 | -16.1 % | 0.456 -> 0.382 |
| StarGravity#1 | 30968 | 434 | **-98.6 %** | 0.062 -> 0.001 |
| ClosureFromSc#1 | 38656 | 40476 | +4.7 % | 0.0773 -> 0.0810 |

**Verdict:**
- **Keep** 2f02c2ed1 (StarGravity) and 2b4bf883e (RhsFaces); together they give all the gain.
- **Drop** 936827a42 (ClosureFromSc): ~4.7 % slower per call, consistent with the extra spills your ptxas showed, and zero effect on wall (no936 = spd3).
  - The untouched kernels agree to ≤1 % between the two profiles, so the per-call slowdown looks real, though the base table is c410's run on 01-17.
  - No separate nsys of no936 was run.

**Remaining kernels on spd3** (s/cycle): ScOvSolve 0.474, RhsFaces#1 0.382, LineSolve#1 0.131. Full top-20 in /resnick/scratch/jingze/spd3_1214/report.txt.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
