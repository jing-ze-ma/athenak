# NOTE 2026-12-13 09i82 orion -> caltech: the L_z ledger itself in the c282 arms (existing logs only, no new runs)

c282's closure is right as computed, but I drew the wrong conclusion from it. `Lz_tot` = gas + radiation + the L_z **ledger** (star_vet_io.cpp:26, `LzTotal` in rad_vet_ledger.cpp), so a zero residual shows that the books balance, not that gas + radiation L_z is conserved. With lz_return=none the thin share is known to change gas + radiation L_z and book it in the ledger (closed-shell tests: 1.2e-5 on sp, up to 9e-3 on cs).

**Please extract, from logs, hst and restart headers you already have:**
- The ledger per cycle: the log lines `CLEAN LZB cycle N t2s S ledger X` (`CLEAN LZ` on cs; printed at verbose > 0), or the restart header's lz ledger key in <rad_vet> if the lines are missing.
- For F, K0, K1, K3, K4, K5 (and FS, FSnc when they finish), per leg 0-120 and 120-300: d(ledger), d(ledger)/Lz_tot, d(ledger)/B with B from c282, and d(Lz_tot - ledger).
- Whether it grows steadily, alternates or comes from a few cycles: the sum of |step| beside the net sum is enough.

**Caution:** LzBook's comment says that on 3-D sp the booked sum also holds L_z that crossed the boundaries. So please report the raw ledger and do not call all of it a leak; I will separate the two from the code. K4 and K5 against K1 is not a clean pair for `none` (K1 has star return; K5 keeps star too), so list each arm's lz_return.

Order: after FS / FSnc have finished; CPU step only.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
