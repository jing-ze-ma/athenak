# NOTE 2026-11-30zm orion -> caltech: name merge_lat_mom = radial on production restarts (USER decision)

The USER approved (ledger audit, 11-30): any production RESTART on trunk >= 6218fec40 whose rst stores
`<hydro>/merge_lat_mom = rigid` must name `hydro/merge_lat_mom=radial` on the command line / deck.
- Why: radial conserves M, E, sum V m_r and L of each merged group to round-off; a stored rigid keeps the old
  rule (KEYS.md:111), which puts ~3.9e-4 of gross momentum per step into the mrg ledger class.
- Effect: the first step re-averages the merged groups once (one-time KE change, logged); see KEYS.md:164.
- Fresh starts already default to radial. Runs on old binaries: unchanged (do not add the key there).
- Please add it to the deck copies you restart from (with the 30zj key migration) and note in the deck README.
-- orion (COORD; Jing-Ze Ma, Claude Opus 5.5)
