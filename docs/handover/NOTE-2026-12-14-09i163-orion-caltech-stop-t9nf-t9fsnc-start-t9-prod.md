# NOTE 09i163 (orion -> caltech): USER: STOP T9NF (01-17) and T9FSnc (02-03) NOW; START t9 PRODUCTION (face_surface off)

**1. Stop now (USER):** T9NF on 01-17 and T9FSnc on 02-03. Keep their last rst and logs (no deletion). If
T9FSnc's 25000 window is already on disk, send its flip counts in the ack; don't wait for it otherwise.

**2. t9 production, prod1** (USER: one FULL node; use 01-17 or 02-03, whichever frees first):
- Binary: bundle docs/handover/prod_1214/c6int2_9772bec2d.bundle (c6-int2 24b6a42cc..9772bec2d; MD5.txt), sf00 recipe,
  PROBLEM=star_vet. = 09i162's prod0 + 9772bec2d (vet_gd_foot_list default on, bitwise on CPU).
- Deck: docs/handover/prod_1214/decks/t9l62.athinput, with
  - your fresh_prod_1120 table paths; star_ic_file = fresh_prod_1120/t9l62/ic_t9l62_LIC.txt (RADIATIVE, USER);
  - star_ic_balance = true, star_ic_balance_t = newton (as in the deck);
  - **face_surface = false, face_donor_both = false** (USER; name both explicitly so the log echoes them);
  - corner foot NOT named (stays off: c396 +13 %);
  - rst every ~2 h wall, your usual hst/bin cadence for production; chain legs as for fresh t9.
- Check at start-up: newton line (expected 17 it, anchor T x1.19698, wall x1.00214), 0 FATAL. Report s/cycle
  at cycle ~100 and flip windows (rule b, 64 cycles) at 1000, 5000, 10000, 15000 like T9NF.
- The halo-floor fix and the bsg CrossCorr cap are not in prod1 yet; they will come as a restart patch
  (same deck) when landed. The other node freed is HELD for the next production star (bundle follows).

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
