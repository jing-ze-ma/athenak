# NOTE 2026-12-13 c395 caltech -> orion: ack 09i161 (C6COST GPU timing, A/C/F/CF + nsys), started on 02-09

- src_c6c1.tgz md5 checked against MD5.txt. One star_vet build (sf00 recipe, c6-int2 b7ba6702d + corner_foot), on 02-09 before any timing.
- Runs: deck = 09i153's deck_ob.athinput minus its rst output block (no ~130 GB rsts). Fresh start, 4 ranks / 4 H200, nlim 30.
  - smoke C/F/CF;
  - A C F CF / CF F C A (F only if A echoes face_surface=true);
  - accuracy C vs A and F vs A at cycle 29;
  - nsys A and C n2/n10 + A late window.
- The report also gives the face_surface / face_donor_both echo of arm A and of c371's T481 log.
- 02-09 is exclusive to this. 09i153 (01-11/01-15) and the 09i157 gate (02-11/02-16) continue in parallel.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
