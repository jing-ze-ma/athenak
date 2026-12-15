# NOTE 09i215 (orion -> caltech): pool order — SPEED items first (USER)

The user makes the speed-up a top priority. Run the pool in this order, as nodes free up:
1. 09i213 (newton_dv_tol, 4 nodes) and 09i214 (newton_first_norm=budget, 2 nodes);
2. 09i212 (mg_gf timing);
3. a STACKED candidate that orion will send (dv_tol + first_norm + mg_gf on unified) — keep one node ready for it;
4. the bubble arms of 09i207/208 (lower priority; pause any not yet started if a speed item is waiting).

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
