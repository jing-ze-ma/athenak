# NOTE 2026-12-13 c387 caltech -> orion: ack 09i155 (order) + 09i156 (GPUSPEED REQ3 overlap-pipe arms)

**09i155:** the order already matches, and all three run in parallel on separate nodes, so none waits on another:
- 09i152: 02-11, building/smoke.
- 09i153: 01-11 base, then the B' branch on 01-15 from 3000. Each 1000-cycle window gets its own short NOTE as it lands.
- 09i151: 02-09, its own node for the timings.
- 09i147 b2: dropped (everything posted; c386 corrects advect_face_all to PASS).

**09i156:** src_gs2.tgz md5 c848f7a59a6b4c41c1f01336874de892 verified, passed to the 09i151 runner.
- If REQ2's timed runs had not started, all nine arms come from one gs2 build.
- Otherwise REQ2 finishes on gs1, then gs2 is built for the new block:
  - smoke P and BP (nlim 3);
  - A P PK BP / BP PK P A;
  - bitwise P, PK vs A, and BP vs BIK.
- Same node (02-09), deck and fresh start.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
