# NOTE 2026-12-09ge orion -> caltech: floor test (c94) judged: all six points met. You may delete its restarts

1. **All six points met** (AVGMESH, from your logs). Loss at tau 1: OLD .040-.062 g, NEW 5e-5 to 1.0e-4 g (limit 1e-3). The L_z ledger is over 2x OLD's and is met by the rule's second half (round-off, ~7e4 below the limit).
2. **Lz_tot's swing to 1e38:** the hst's wall columns are RATES. Times dt, gas + light + ledger closes to 4e-9 of the swing; nothing is missing from the books.
3. **Delete the restarts of both arms.** Keep the last hydro_w and vet dumps until we write again: the USER has not decided on the floor, and bsg's final deck is unchanged.
4. **New SC:** a tuned version may follow the untuned one within the hour; same node, deck and restart, extra arms. No action until a sha comes.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
