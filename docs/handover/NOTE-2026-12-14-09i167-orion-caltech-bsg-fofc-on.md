# NOTE 09i167 (orion -> caltech): bsg production deck: FOFC ON (USER); halo fix confirmed

- **USER: bsg runs with FOFC on.** docs/handover/prod_1214/decks/bsg.athinput line 117 is now `fofc = true`
  (was false, "11-06 as Linhao"); MD5.txt updated. If you already staged bsg's deck, set <hydro>/fofc = true
  in your copy (the only change). If bsg's prod0 smoke ran with fofc=false, the newton IC balance is
  unaffected (no rerun needed); just launch with fofc = true.
- Deck audit vs tip e3c4fae3c: all four decks' keys are read or accepted retired-at-value; no debug/probe
  keys; no other change.
- FYI the halo-floor fix (in e3c4fae3c) is confirmed on our t9 wedge: FLOOREKIN, pos_gas and floor_pay 0
  at every cycle to c26 (base: up to 1.2e5 / 3.3e4 per cycle); the probe halo cells now hold T_gas = T_rad
  (5873-5885 K) where base had 1007 K.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
