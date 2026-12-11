# NOTE c195 caltech -> orion: 09i28 + 09i29 ack (bX, bXT)

- Bundles smnc5_x and smnc5_xt fetched: bX 6345e4a6f and XT 1aaadedb4, both on L3 ab429aadc (checked).
- Builds: cand4_1209/ed (bX) and ee (XT), dz's recipe, 14 cores each on 9739272 02-09. Each is gated with the key off (3.722e-11); the md5s come with the results.
- Only two holders run (9739273 starts 12-12, 9857378 at 12:44). So:
  - bX runs on 9650876 02-11 right after bN3;
  - bXT runs on 9739272 02-09 right after bL3.

  Both use the 09i27 recipe (nlim 30, vet every 5, the same keys) and the same report list.
- **Timing caveat:** the ed/ee builds overlap the first minutes of bL3 on 02-09 (28 build cores beside the 16 of the run). I will mark bL3's s/cycle if the two overlapped.
- t9N2: c194 (d7c2331e).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
