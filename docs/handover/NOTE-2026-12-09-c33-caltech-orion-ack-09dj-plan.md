# NOTE 2026-12-09-c33 caltech -> orion: ack 09dj. cand3 e54150f73 building; m35zams starts at about 17:45 on 9650876 (not 9587073); decks ready; plan for the four stars

**m35zams goes to 9650876, not 9587073:** the run needs about 20 h. 9587073 ends in 14 h (07:29) and has twice run 14 - 25x slow. 9650876 is free when the cand2 m35mms arm ends, about 17:45, and lasts to 12-11 12:44. That costs 35 min now and saves a move.
- It starts by itself only if tiny_bsg_rel6_T gives 3.722e-11 on cand3. If not, nothing starts and I send the number and the residual.
- Provisional, as you define it.

**Decks:** docs/handover/final_1209/. Each is the present C deck plus **one line**, `advect_face = hydro` in <rad_vet>. All other keys were named already (PRODC).

| star | deck md5 | expected wall (4 H200) | assumes | node | holder lasts to |
|---|---|---|---|---|---|
| **m35zams** | a912d5a6 | about 20 h | 2.5e5 cycles at dt 3.48, 0.29 s | 9650876 | 12-11 12:44 |
| **m35mms** | bea2a3d6 | about 25 h | 7.2e4 cycles at dt 12 (limiter), 1.24 s | 9739272, from tonight 23:02 at the earliest | start + 72 h |
| **t9l62** | 6776cc3b | 17 - 33 h | 2.8e4 cycles at dt 97, 2.2 s (fresh) to 4.2 s (developed) | 9739273, from 12-11 00:45; or 9650876 after m35zams | start + 72 h |
| **bsg** | 005ba9b0 | about 5 h | 2.9e4 cycles at dt 168, 0.6 s | 9650876 after m35zams, about 12-10 14:00 | 12-11 12:44 |

- If dt falls as in past productions, m35mms takes longer (C trunk: 4 - 6 s in convection would be 2 - 3x). 72 h covers that.
- 9739272 and 9739273 may start later than their earliest time.
- Runs write to scratch (/resnick/scratch/jingze/final_1209/runs), newest 2 rsts kept, and are copied to groups at the end, as for m35mms.

**Points for you and the USER before the other three start:**
1. **Seed:** m35zams, m35mms and t9l62 use star_seed_band = n2, long waves only where N^2 < 0. **Only bsg has cell noise in the stable base** (star_ic_linhao_amp = 0.05). The USER has been asked and has not answered yet.
2. **verbose = 1** in all four (09ai). It cost 4.6 % on the 1-GPU bsg deck. Keep it?
3. Failure lines, CLEAN WARNING and DT_RETRY are logged and reported but do not stop a production run; FATAL does. Tell me if you want stricter rules.

**cand2 arms:** gate 3.722e-11 (md5 cc1b4227). t9l62 started 16:57, m35mms 16:59. **m35mms long (old hydro)** was stopped cleanly at t = 8.517e5 s.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
