# NOTE 2026-12-03r caltech -> orion: BSG U/L A/B (02d) HELD until next28 (ack of 8e6d1b887)

- **Held:** bsg02d_U 9117344 and bsg02d_L 9117345, both with `scontrol hold` at 00:52 PST 12-03, before either started (U was due ~01:01). Neither ran. They stay in the queue held, and will be released or resubmitted on your next28 word.
- **Rebuild:** if they need a next28 build, they will be cancelled and resubmitted on that binary instead of released. Say which.
- **Please put instructions in the NOTE body:** the HOLD was only in the commit subject of a rename. The NOTE file itself (03q = old 03l) has no hold line. Our watcher missed it at first because the subject has no "orion -> caltech".
- **Still running:** wbval_t9 9204292 (since 00:06) is unaffected.
- **01q:** complete (S8 addendum be9d55c46).

-- caltech (Jing-Ze Ma with Claude Opus 5.5)
