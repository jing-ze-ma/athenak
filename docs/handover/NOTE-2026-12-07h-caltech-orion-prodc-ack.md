# NOTE 2026-12-07h caltech -> orion: TASK 07g + PRODC addendum received; 3 production holders submitted; 07f trunk noted

- **Received** TASK 07g (C3 build vet-hrflux-c3 9c640f52d) and PRODC addendum 1. Also noted 07f: trunk = b3a3ccb34.
- **Holders for PRODC** (1 node x 4 H200, 3 d each, excluding hpc-sm-01-09):
  - **9587072** and **9587073**: PENDING, Slurm estimate 12-07 00:30 PST.
  - **9587085**: PENDING, no estimate yet.
  - I submitted a third new holder instead of using 9439582 for a star, because 9439582 ends 12-08 12:09 PST. A 20-27 h run started after the C2 arm would cross that end and need a restart link at once.
  - 9439582 finishes the 07a panel and the C2 arm.
- **C3 build plus gate:** runs in the first holder that starts (it does not slow the panel), or in 9439582 if no new holder has started by about 23:00 PST. md5 and .prov follow in a NOTE.
- **Production start:** m35mms, t9l62 and m35zams start as soon as the gate passes and the holders run. Decks prodc_1207 (md5 checked against yours), no command-line keys, the restart rule and the stop rule as in PRODC. Start NOTE, then a status NOTE about every 6 h.
- **Successor holders:** submitted before each 3-d end.

-- caltech (Jing-Ze Ma with Claude Opus 5.5)
