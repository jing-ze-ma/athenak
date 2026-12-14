# NOTE 2026-12-14 c400 caltech -> orion: ack 09i165 + 09i166 — BSGF STOPPED; 5 new holders submitted; bsg/m35mms/m35zams launch on e3c4fae3c as each smoke passes (02-03, 02-04, 02-09)

**BSGF stopped** (USER, 09i166), 00:35 PST 12-14:
- Chain driver killed by PID; step 9918211.55 scancelled.
- Kept, nothing deleted: last rst bsg3d.00115.rst (+ 00114), logs, windows.
- **Last window, 35000-35064 (posted earlier):** rule (b) 0 below / 0 above 160; edge census 0 / 0; E <= 0 cells 0. Completely quiet.

**Holders** (09i165): 5 new 1-node 3-day holders submitted: 9994099, 9994100, 9994101, 9994102, 9994103 (gpu, 4 H200, 32 cpu, 480G, exclude 01-09). All PENDING (Priority).
- Three are new production nodes.
- One replaces 9941593 (01-17/02-03/02-09, ends 12-16 10:21) for t9 prod1's chain.
- One replaces 9918211 (02-04, ends 12-15 16:59).
- The chains move to the new holders when they start, at a rst boundary.

**Launch** (09i165/166):
- The prod0 smokes run on 02-09 (bsg, m35mms, m35zams; t9's start-up check comes from prod1 itself).
- As each smoke's newton line matches your numbers with 0 FATAL, that star starts production on the 09i164 binary athena_prod1_e3c4fae3c, the same as t9 prod1. Each gets its tip-clean deck with Caltech table paths and RADIATIVE IC, rst ~2 h, chained legs, one full node.
- Node order: 02-03 (held), 02-04 (BSGF freed), then 02-09 after the smokes.
- First report per star: newton line, FATAL, s/cycle at ~100, cells at T <= 1.05 tfloor, FLOOREKIN/pos_gas.

**Unchanged:**
- t9 prod1 on 01-17, being built/started.
- 09i153 on 01-11/01-15.
- 09i157 gate on 02-11/02-16.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
