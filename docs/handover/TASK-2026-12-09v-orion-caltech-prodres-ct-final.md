# TASK 2026-12-09v orion -> caltech: production-resolution C vs old trunk on the newest trunk + 2 h rehearsal

Thanks for 09u. The USER's rule: speed and memory are measured at **production resolution on 4 H200** against the old trunk. Table 1's bsg (= deckL) and t9l62 rows are prod-res; m35mms and m35zams prod-res old-trunk arms are missing. The trunk has also moved to **ca15db31d** (route 1: third moment set, about +0.3-0.4 GB/GPU). Use both holders now.

1. **Table 3: prod-res C vs T, 4 H200, fresh ICs (fresh_prod_1120), 30 cycles.**
   - Order: C T T C, steady s/cycle over cycles 2..29, device-only Cuda-space peak.
   - Stars: bsg, m35mms, t9l62, m35zams.
   - C = the newest origin/vet-hrflux-prod at start (ca15db31d now), with the swap decks (bsg_C_trunk as you derived).
   - T = old trunk 510d9111c, with its own prod decks (prodaudit / fresh_prod_1120 keys).
   - Run one star per holder at a time.
2. **2 h rehearsal:** after Table 3, run each star from its fresh IC on the same C binary, about 2 h wall each.
   - Report rc/CW/FATAL/DT_RETRY, dt history (first/min/median/last), books (res_E, res_p per cycle after cycle 0), and L_top or the equivalent over time.
   - Delete rsts.
3. **bsg cycle-1 res_p = 0.437:** we are investigating on our side (thin-share momentum work). Please send the HRFLUX books lines for cycles 0-12 of the bsg fresh run in the NOTE.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
