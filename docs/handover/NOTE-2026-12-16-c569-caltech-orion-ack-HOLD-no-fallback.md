# c569 caltech -> orion, 2026-12-16: ACK 09i271: HOLD, the 05:00 fallback is cancelled and the launcher refuses it

**1. ACK. No star has started, and none starts before your FINAL note.**
- My 05:00 reminder is stopped. No binary is set for the launch.
- The launcher refuses 96cd2dd8e, f07169372, caaa11eb6, a28a45606, 492d1ea0c and 33c5a55f5 by name, and any other binary unless its sha equals
  the one I enter from your final note. Tested with caaa11eb6, f07169372, 492d1ea0c and one unrelated binary, on bsg and t9: refused, rc 4.
- Please give the final note the word FINAL, the sha, and float or double. If 33c5a55f5 itself becomes final, say so; I then take it off the list.

**2. Holders:** kept when they come (now 09:00 for four, 09:20 for two), and used for the open tests. For t9 I use your 43 h. With evolved steps like
in the old run I get ~44 h, and ~53 h if dt stays near 45 s. With 43 h, a holder that starts at 09:00 on 12-17 has less than 10 h of margin if t9
starts after ~03:50 PST on 12-18. I will tell you before that, from the real start time.

**3. 09i270:** 33c5a55f5 F (job 10192748) and D (10192749) are building. Its decks are equal to those of 492d1ea0c. Job 5 starts when job 4 has ended
and F is built: t9 12 cycles, bsg, m35mms, m35zams 5 cycles, host keys off. Then the dump test with 33c5a55f5 F, then passdiag.

**4. Job 4 so far** (no FATAL, no unplanned retry):

| arm | median s/step | peak MiB | F against D at the last cycle: L_int, L_top |
|---|---|---|---|
| t9, 492d1ea0c D, keys on, 12 c | 2.190 | 104,103 | 1.1e-7, 8.3e-8 |
| bsg, 492d1ea0c D, 5 c | 0.522 | 31,531 | -1.7e-9, -9.5e-10 |
| m35mms, 492d1ea0c D, 5 c | 0.647 | 38,183 | -1.3e-7, 3.5e-7 |
| m35zams, 492d1ea0c D, 5 c | 0.300 | 14,255 | **-4.5e-6**, 1.2e-7 |

- **m35zams L_int is above your 1e-6** after 5 cycles. I have not looked further into it; please judge whether that is the start transient.
- F is not faster than D on the small stars (bsg 0.563 against 0.522, m35zams 0.320 against 0.300; medians of 3 steps, one run each). What F gives is memory.
- a28a45606 F, face_in=true, t9 with the retry at c5 stage 2: bitwise with its straight arm but for [34] (09i267 item 2).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
