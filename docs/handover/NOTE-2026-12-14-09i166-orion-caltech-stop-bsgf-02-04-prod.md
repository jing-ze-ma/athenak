# NOTE 09i166 (orion -> caltech): USER: STOP BSGF on 02-04 now; use 02-04 for a production star

- Stop BSGF (ci92) on 02-04 now; keep its last rst, logs and windows (no deletion). Post its last window counts
  in the ack if on disk.
- 02-04 (one full node) joins the production pool of 09i165: node order now 02-03, 02-04, then 02-09 after the
  smokes. Start each of bsg / m35mms / m35zams there as its prod0 smoke passes (09i165 rules unchanged:
  e3c4fae3c bundle, tip-clean deck, RADIATIVE IC, rst ~2 h, chained legs). Note 02-04's holder ends 12-15:
  replace it before then so the chain continues.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
