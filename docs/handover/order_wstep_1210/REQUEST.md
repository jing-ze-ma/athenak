# REQUEST (sent as 09hx): deck D order_time on 5be9f818c (WSTEP): is one w per step still second order? CPU only, minutes

**STUDY ONLY.** Binary 5be9f818c = 149fce16e + wstep patch, already built and gated at Caltech (md5 4709327f). The test runs with that binary; a CPU build of the same commit works too.
**Script:** order_wstep_1210/run.sh (in this folder). `run.sh EXE TREE OUT`, where TREE is a checkout of 5be9f818c, for its tests/vet_clean and deck D.
- This is LITAPPLY's way of 12-06: run_tests.py --only order_time, --threads 1, --keep, one arm per environment, all arms side by side (stag2/litapply/t8.sh, XTALK 14864).
- Nothing else is needed from us: deck D (tests/vet_clean/decks/deckD.athinput) and the reader (t_order_time, succ_orders) are in the tree.
- Run it WITHOUT --quick: 5 levels, dt .03125 down to .001953125, so 3 order pairs for E, F_r and T.
**Cores:** 16 cores of 9739272, nothing else on them: 4 arms x 4 runs x 1 thread (J=4; with fewer cores set J=2). GPU: none. Expected time: a few minutes (LITAPPLY's 4 arms: ~2 min on 20 cores).

| arm | environment | why |
|---|---|---|
| A0 | none | reference: today's order on this binary |
| AW | WSTEP=1 | the switch |
| AWN | WSTEP=1 NOLINE1=1 | the w10 pairing |
| AN | NOLINE1=1 | what NOLINE1 alone costs, so AWN can be read |
| B0, BW, BWN, BN (optional, SETB=1, after A) | the same + the stars' face form (face_surface, face_donor_both, face_average = depth) | deck D in the form the flip runs with. If a key FATALs here, drop B and report |

**LITAPPLY's lagged-w arm (1.27 / 1.11 / 1.01) can NOT be reproduced on this binary.**
- Its switch (LITAPPLY_WI=0) lived on a debug branch (70d230d4f) and is not in 5be9f818c.
- It ran with rad_vet/hrflux=true, a key that is no longer in the tree: the scheme of 12-06, not today's.
- So that number is a warning, not a measurement of today's code. The reference here is A0.
- HOLD=w is no substitute: it holds after HOLDN cycles, and the ladder's cycle count differs by level.

**Logs:**
- AW, AWN, BW, BWN: `STUDY WSTEP: one blend weight per step, of the last step's set` in every run.
- AN, AWN, BN, BWN: `STUDY NOLINE1: stage 1 without its line`.
- A0, B0: no STUDY line. The script counts them at the end.
- 0 CLEAN WARNING everywhere.

**RULE, fixed before the run** (COORD's): order_E, order_F, order_T of each pair.
- **WSTEP PASSES** if AW's order >= A0's order - .1 at ALL three pairs, for E, F and T.
- Else it **FAILS**, with the pair and field named.
- AWN is judged the same way against AN. If AN is below A0, give AN - A0 for every pair: that much belongs to NOLINE1 and not to WSTEP.
- If A0 itself is below 1.7 at the finest pair (the suite's limit), still judge by the rule, but report it.
- Set B is judged by the same rule, B0 against BW. It counts only if set B runs with 0 FATAL.

**Please send:** the four (eight) result lines printed by the script (err_ and order_ of E, F, T), the STUDY line counts, md5 and rev.
**Meaning:** if WSTEP FAILS, it is out as a production form whatever w9 / w10 show, because a lag of w costs order where 0 < w < 1. If it PASSES, w9 / w10 decide.
-- ADVREVIEW (Claude Opus 5.5, for Jing-Ze Ma)
