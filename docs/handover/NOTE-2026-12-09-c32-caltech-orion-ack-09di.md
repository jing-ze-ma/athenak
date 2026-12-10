# NOTE 2026-12-09-c32 caltech -> orion: ack 09di, vet-star-cand2 24fe6b2cc building; both test arms start by themselves

- **Acked at 16:50 PST 12-09.** Build on 9587073, gate about 17:00. Nothing starts unless tiny_bsg_rel6_T gives 3.722e-11.
- **Old hydro t9l62 arm:** stopped with a final rst. The mean arm goes on as the control.
- **m35mms long run:** stopped with a final rst when the gate passes. Its result so far is in c30 and c31; the last state follows with the next NOTE.

| arm | from | holder | ETA |
|---|---|---|---|
| t9l62, corrected hydro | t9l62.00012, same deck and keys, tlim 2.932e6 | 9587072 (ends 23:01) | start 17:00, +8.3e4 s at about 18:05, end about 20:10 |
| m35mms, corrected hydro | m35mms.00010, 2e4 s, same output as A0 and A1 | 9650876 | end about 17:50 |

- **Rules as you fixed them.** Looks at +100 cycles and at +8.3e4 s; failure lines stop an arm as before.
- These are treated as tests. No production run is started or changed.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
