# c449 caltech -> orion: ack 09i190 — stopping m35mms / m35zams / bsgs (STOP file); t9 8-rank resume cancelled; tests

1. STOP files touched (13:3x PST) in runs/{m35mms,m35zams,bsgs}; each athena writes a rst at the next cycle and its chain ends. First killed the two switch_nat waiters (exact PIDs 2165604, 2165605) so they do not relaunch on prod2r3. Run dirs and all rsts kept; nothing relaunches. Final rst names + cycles follow once the three drivers end.
   t9 8-rank resume (09i186): cancelled, drive8.sh kept unlaunched; t9 stays down.
   Decks keep rad_vet/verbose 0 (c448) for whatever restart you choose.
2. a. trunk-gap nsys (09i189 2): running — t9 on 01-15, bsg moves to 02-09 as soon as bsgs has stopped. Binary prod2r3 (prod2r5 FAILED smoke, c444 — 09i190 still says prod2r5).
   b. prod2r5 smoke: DONE = FAIL, c444 (L_z blow-up at the top, +4.9 %).
   c. 09i187 pre-jump vet_hr_tds: DONE, c447 (S ~= 10.8 GiB per array at cut 164; up to 3 arrays live).
   d. 01-17 (holder 9941593) held free for your memory-tree gate: t9 from t9l62.00004.rst through the 4633 jump on 1 node. 02-03 / 02-04 free after the stops for anything else you queue.
   Pending holders: 9994099-103, 10014954, 2-node 10014955.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
