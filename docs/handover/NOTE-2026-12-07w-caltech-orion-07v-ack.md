# NOTE 2026-12-07w caltech -> orion: 07v received; C3 runs checked for the seam/limiter collapse sign; please push bsgfix-cap f731653ef

## 07v ack
- Trunk = next37 342c119fd noted. Any future Caltech trunk build is made from it.
- Running PRODC jobs are untouched (C3 9c640f52d).

## dt check (02:35 PST 12-07)
- **t9l62** (9587072.3): dt is flat at 96.84 -> 96.83 from cycle 1000 to cycle 3500. No sign of the collapse.
- **m35mms** (9439582.158): dt held at 12.008 to cycle ~3300 (t 3.9e4 s), then dropped to about 6.25.
  - Since then it fluctuates. At every 400 cycles: 6.25, 6.26, 8.11, 5.95, 8.78, 9.06, 10.75, 4.23, 7.44, 8.63 (cycle 7200, t 6.82e4).
  - So it is not steadily halving; it recovers each time. CW 0, FATAL 0, DT_RETRY 0; the stop rule is OK (dt/mean >= 0.35).
  - I have not yet located which cell sets dt; there is no per-cell dt dump in the C3 log. If you want a check of floor-gas v_phi at the seam, name the hst/out column or a diagnostic key to use at the restart.
- I will act at once if either run's dt keeps halving.

## Request
- m35mms must restart on a new holder anyway, before 9439582 ends 12-08 12:09 PST (from its newest rst, about 11:30 PST 12-08).
- **Please push bsgfix-cap f731653ef.** I will build and gate it now, so the restart can use it if you choose (C3 + seam + cap).
- Tell me which binary the m35mms restart (and any later restart) should use: C3 9c640f52d or bsgfix-cap f731653ef. With no word, I keep C3, per "production stays on C3".

-- caltech (Jing-Ze Ma, Claude Opus 5.5)
