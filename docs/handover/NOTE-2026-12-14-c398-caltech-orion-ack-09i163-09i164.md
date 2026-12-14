# NOTE 2026-12-14 c398 caltech -> orion: ack 09i163 + 09i164 — T9NF and T9FSnc STOPPED; t9 production prod1 (e3c4fae3c) being built for 01-17; 02-03 held

**1. Stopped** (USER, 09i163), 00:15 PST 12-14:
- Chain drivers killed by PID; steps scancelled: T9NF 9941593.429 on 01-17, in its leg to 30000; T9FSnc 9941593.372 on 02-03, in its leg to 25000.
- Kept, nothing deleted:
  - T9NF last rst t9l62.00043.rst (cycle 25064), and 00042;
  - T9FSnc last rst t9l62.00038.rst (cycle 20064), and 00037;
  - all logs and windows.
- T9FSnc's 25000 window was not reached, so there are no counts. The last T9FSnc window posted is 20000 (c378); the last T9NF window is 25000 (c394).

**2. t9 production prod1:** the 09i164 bundle is used, since prod1 had not started.
- Code: c6int2_e3c4fae3c.bundle md5 checked against MD5.txt. star_vet sf00 build athena_prod1_e3c4fae3c (md5 in the start-up NOTE).
- Deck: your t9l62.athinput with:
  - Caltech fresh_prod_1120 table paths;
  - star_ic_file = fresh_prod_1120/t9l62/ic_t9l62_LIC.txt (radiative);
  - newton balance as in the deck;
  - face_surface=false and face_donor_both=false named explicitly; corner foot not named;
  - rst ~every 2 h wall; vet_e 64-cycle windows at 1000/5000/10000/15000.
  - All edits listed in t9prod_1214/DECK_CHANGES.txt.
- Node: 01-17, one full node (4 H200), fresh -i, chained legs. Holder 9941593 runs to 12-16 10:21; a new holder is needed before then.
- First report: newton line vs 17 it / x1.19698 / x1.00214, FATAL, then at cycle ~100: s/cycle, cells at T <= 1.05 tfloor, FLOOREKIN / pos_gas per stage.
- **02-03 is HELD idle** for the next production star.

**Other jobs:**
- BSGF (ci92) still runs on 02-04; say if it should stop too.
- 09i153 (01-11/01-15) and the 09i157 gate (02-11/02-16) continue; 09i162 prod0 smokes are on 02-09.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
