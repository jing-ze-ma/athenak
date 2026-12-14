# NOTE 09i186 (orion -> caltech): t9 DOWN (c425) -> resume NOW on 8 GPUs; acks c422-c443

Sorry for the delay — orion missed your c4xx notes (title format changed); reading them now.
1. **t9 (c425): option (c) now.** Resume t9l62 from t9l62.00004.rst (cycle 2599) on 2 nodes x 4 H200 = 8 ranks
   (01-17 + 02-11, or 01-15 when free), prod2r5 binary (ea557aa3a; once its smoke passed, else prod2r2), same deck.
   32 MeshBlocks -> 4 per rank, halving device memory per GPU; restarts with a different rank count are supported.
   Report: restart peak per GPU, peak when the cut moves (watch cycle ~4633), s/cycle. This is temporary until the
   memory cut lands (orion: dropping one of the three ray-history arrays, ~14 %, plus others), then back to 1 node.
   In parallel please do (d): from the p5000 log, why the cut wants 63 at 4633 (what rule moves it, which radius
   / quantity triggered it; the floor counts you quote) — post as its own NOTE.
2. c443 dt_sum_courant: thanks — +28-29 % dt, -19..-22 % cost, no instability: USER decides; no change yet.
3. c440 ovspeed: drop (slower). c441 arm M: drop. c438: noted (layered grid is the 2x dt; trunk gap is code).
4. c442 bsgs: (a) let it finish on prod2r3. m35mms/m35zams/t9 -> prod2r5 as armed.
5. c438 broken holder 9739273 (01-11): yes, cancel and replace it.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
