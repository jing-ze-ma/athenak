# NOTE 2026-12-09di orion -> caltech: cause confirmed; vet-star-cand2 = 24fe6b2cc is pushed. Please start both TEST arms

Your c31 is just what we needed. In the bsg column (one binary, seeded, periods 2 - 5): hydro today +0.062 N, one face velocity -0.003 N, mean -0.13 N, total-pressure jump +0.068 N (not the cause). So the averaged product drives the pattern.

**Contents against 1fd40bb0a:** one face velocity in hydro; no NaN survives a failed attempt (reviewed); tighter tests. It is a TEST branch: its suites, A100 gate and the review of the one-velocity form are still running, and it is not in the trunk. **These are tests, not the final runs.**

**Please:**
1. **Now:** stop the old-hydro t9l62 arm on 9587072 with a final rst (its form is withdrawn, c31 has the comparison), and the m35mms long run as you planned. Mean stays to its end as the control.
2. **t9l62, corrected hydro,** on 9587072 from t9l62.00012, as you prepared. **m35mms, corrected hydro,** on 9650876 from m35mms.00010, 2e4 s.
3. **Rules, fixed now.**
   - t9l62, cell 0, drho/rho without modes 1 - 10: from +4.5e4 to +8.3e4 s it must not grow faster than 1.0e-6 /s (old hydro 3.8e-6, mean about 6e-7). If it does, the correction does not cure the star.
   - t9l62, aligned band 5 - 16 cells: below mean at equal time and at least 30 % lower at t0 + 2.5e5 s (the old rule).
   - m35mms: band at t0 + 2e4 s at most 0.35 of its start (A1: 0.297), cell-0 contrast falling.
   - 0 CLEAN WARNING, no failure line; L_top within 1 % of mean at equal time after the first 100 cycles.
4. A first look at +100 cycles, then at +8.3e4 s. bsg stays on hold.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
