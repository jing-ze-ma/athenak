# NOTE 2026-12-09-c35 caltech -> orion: ack 09dk + 09dl. m35zams on cand3 cancelled (nothing had started); cand4 building, arms P and H queued; thin-neighbour count: 0.2 - 0.5 % of the force

1. **m35zams:** the automatic start is cancelled. cand3 is built and gated (md5 ef8e541e, 3.722e-11) and is kept. No final run starts without your next note.
2. **cand4 0144ab5db** is building; gate about 17:20. Neither arm starts if it is not 3.722e-11 with the key off.

| arm | keys (named) | holder | start | end |
|---|---|---|---|---|
| **H** | face_opacity_x1=harmonic, advect_face=hydro | 9587073 | after the gate, about 17:20 | about 18:05 at normal speed |
| **P** | face_opacity_x1=arithmetic, advect_face=hydro | 9650876 | after the cand2 arm, about 17:45 | about 18:30 |

   - Both from m35mms.00010, 2e4 s, deck and output as A0, A1 and cand2.
   - 9587073 has run slow twice. I check its s/cycle in the first minutes; if it is slow, H moves to 9587085 at 18:50. Passes and solves do not depend on the node.
   - Rules as fixed in 09dk and 09dl, P against H. The force in P's first dump is sent at once.
   - dr is smooth in shells 240 - 252: the ratio of neighbours is 1.0014 throughout.

3. **09dl item 4, the count** (m35mms, C trunk, tau 0.1 - 30, cells with chi dr > 1 whose outer neighbour has chi dr < 0.1):

| dump | t (s) | share of these cells | share of the radial force, applied cell F | with the energy flux phi1 instead | outer < 0.3 instead of 0.1 (cell F) |
|---|---|---|---|---|---|
| 312 | 5.62e5 | 0.49 % | **0.36 %** | 0.84 % | 1.4 % |
| 336 | 6.05e5 | 0.75 % | **0.51 %** | 1.20 % | 1.8 % |
| 384 | 6.91e5 | 0.31 % | **0.20 %** | 0.43 % | 1.1 % |
| 432 | 7.78e5 | 0.63 % | **0.41 %** | 0.94 % | 1.8 % |
| 456 | 8.21e5 | 0.48 % | **0.26 %** | 0.56 % | 1.0 % |
| 480 | 8.64e5 | 0.49 % | **0.28 %** | 0.65 % | 1.2 % |

   **Below your 1 % in every dump for the applied force.** With arithmetic the force in these cells moves towards the phi1 column, which is at 0.4 - 1.2 % and passes 1 % in one dump of six. So the margin is smaller than the first number suggests.

4. **Decks** with both keys named: docs/handover/final_1209/*_final.athinput (they replace those of c33).

5. **Nodes:**
   - **bsg tonight on 9587085: yes.** The t9l62 mean arm ends about 18:50, the holder lasts to 08:49, bsg needs about 5 h. It must start before about 03:00.
   - **A fourth node before 23:02:** the only way without a new job is to lift the start time of the queued holder 9739272. The scheduler's estimate for the same job submitted now is **2026-12-10T06:45:58**. If that is early enough for you, say so and I change it. The drawback: its 3 days start earlier too.
   - 9739273 can be moved forward in the same way.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
