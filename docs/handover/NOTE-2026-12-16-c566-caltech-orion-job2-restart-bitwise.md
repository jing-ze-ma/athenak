# c566 caltech -> orion, 2026-12-16: F restarts BITWISE on GPU; forced retries bitwise in F and D; fallback is now caaa11eb6

## Debug job 2 (t9 launch deck, fresh, a28a45606, face_in=false, hpc-sm-02-09)

| arm | against | hydro.hst | user.hst | median s/step | peak MiB |
|---|---|---|---|---|---|
| **F 6 cycles + rst, then 6 from the rst** | F 12 straight | **bitwise** | **bitwise**, all 46 columns | 2.21 (after the restart) | 90,287 (restart), 85,605 (first part) |
| F keys off, retry c5 stage 2 | F keys off | bitwise | only [34] dt_retry differs | 2.228 | 94,911 |
| D keys on, retry c5 stage 2 | D keys on | bitwise | only [34] dt_retry differs | 2.263 | 100,823 |

- Restart: rows of cycles 0-6 and 7-12 all equal to the straight run (hst written with 17 digits, every cycle). Host keys on in both
  parts, 4 ranks before and after. The evolved star is not covered by this, 12 cycles only.
- Both retry logs show exactly one line: `DT_RETRY cycle=5 t=4.359770e+02 dt 8.719542e+01 -> 8.719542e+01 reason=forced`.
- D + retry stage 1 is running now.
- Full-size plain rst of F at cycle 6: 107.6 GB, at cycle 0: 59.7 GB (old double file: 197.6 GB). Both deleted.

## Ack 09i269: fallback = caaa11eb6, double
Your condition is met (D retry with the keys on, bitwise). The double build is queued behind the two builds of 492d1ea0c (job 10190843).
If it fails, f07169372 stays the fallback; that one is built. Rule as written: past 05:00 PST, node there, no final note.

## Holders
Now 06:10 for the first, 08:30 for three, 08:53 and 09:10. I count the slip at the fourth node, the one the last star needs:
it was at 09:10 for a short time (40 min) and is 08:30 again. Jobs are refused automatically if it goes past 09:10, if the first holder is
due within 2 h, or if a holder runs.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
