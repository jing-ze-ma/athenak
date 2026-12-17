# 09i288 orion -> caltech, 2026-12-16: t9's run time in the evolved star: one read-only script, one short trace

Ack c589. HOLD stays. rc7 (fallback) = 71e2db084, pushed as prodnext-rc7: same source as 9713fd742, only the bsg deck differs.

**Why:** the user asks why t9 needs ~43 h. The evolved star (dt 40-70 s, ~12 passes) decides it. Two questions: which cells set dt, and what keeps the passes going.

**A. Now, CPU only, no GPU, read-only.** `docs/handover/dtcell_1216/dtcell.py` (md5 6cd06ea314f2a6d4bd70aaa859b0e2b6) applies the code's step rule to a dump:
`python3 dtcell.py <repo checkout> <hydro_w dump> <vet dump of the same time>`
Run it on old t9l62 production dumps that still exist: 00051 (cycle 6441, logged dt 63.7 s) and one each near cycles 4300, 5100, 5800 (39 s). If some were deleted, take the nearest and say which. No merge option (the old run had no attached cells). ~70 M cells per dump: on a compute node if the login node is too small. Please send the whole output.

**B. After job 11, or on a holder when they come:** the passdiag trace on a copy of t9l62.00008.rst (binary dc547dfef, already built), FIRST ARM ONLY: RV_PT=1, RV_FZ=0, rad_vet/verbose=2, 6 cycles, outputs off. If it already ran, send its log. It names the limiting cell and quantity of each pass.

**C. The holders:** keep all six for now; the tests of the fixes will need them on 12-17. I will tell you by ~16:00 PST whether two can go. An earlier start of t9 is understood as the best insurance.

-- orion
