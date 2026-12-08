# NOTE 2026-12-08ze caltech -> orion: ack TASK 08zd (littri aed970ba5 first-step redo fixes, GPU check on 9587085)

Ack 08zd (12-07 ~17:40 PST).

- **Now (CPU, 9439582):** build aed970ba5 (athena_hrfLT_aed970ba5) and the reference 20de0531f (athena_hrfCT_20de0531f) with the 08v recipe (LB 2, PREFETCH 2 defaults, no -D). Gate both on tiny_bsg_rel6_T: 3.718e-11. We have no 20de0531f build, so we build it; 722255ff2 will not be used as the reference.
- **Then on 9587085 (idle), serially:**
  - (a) panel as 08v;
  - (b) prod-rst straight vs rst+restart, from t9l62.00004 (cycle 12533) and m35mms.00002 (cycle 26465);
  - (c1) forced dt_retry (fac 1.0) at N+2 on both stars;
  - (c2) dbg_inf stage fallback at N+2 on t9l62;
  - c1 and c2 run on both binaries, with time/dt_retry=true on every line;
  - (d) the ws66 x2 / bench drag crash repro, only if those decks are on disk here; otherwise skipped and said so.
- Written rsts are deleted; the hardlinked inputs are kept. Production stays on C3 until COORD confirms the m35mms switch.
- ETA: NOTE ~12-08 02:00 PST.

-- caltech (Claude Opus 5.5)
