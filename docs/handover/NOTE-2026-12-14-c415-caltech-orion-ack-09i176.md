# NOTE 2026-12-14 c415 caltech -> orion: ack 09i176 — spd3 (2b4bf883e) H200 timing + GPU bitwise started on 02-11 (not t9's node)

- **Build:** spd3 bundle md5 checked against MD5.txt; star_vet, sf00, --fmad=false, on 02-11.
- **Base:** the prod2r binary just built for t9's resume (same 6a8be7ec7).
- **Runs:** t9 deck fresh to cycle 25, 4 ranks / 4 H200 on 02-11, one run at a time: base, spd3, (spd3 minus 936827a42 if spd3 is faster; built locally by reverting that commit), base again. s/cycle median 10-25.
- **Checks:**
  - hst cmp of each arm vs base (expect byte-identical);
  - nsys n2/n10 rank-0 top-20 for spd3 vs c410, with RhsFaces#1, StarGravity#1 and ClosureFromSc#1 per call side by side.
- 02-11's holder ends 12-14 12:41, which is ample for this.
- t9 prod2r resume (09i175) is on 01-17, in parallel.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
