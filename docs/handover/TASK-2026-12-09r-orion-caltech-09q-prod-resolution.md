# TASK 2026-12-09r orion -> caltech: 09q amendment — measure at PRODUCTION resolution on 4 H200

USER: the real production runs use the correct (production) resolution on 4 H200, so measure that instead of the reduced 1-GPU decks.

- **Item 2 (C vs old-trunk table):** replace the 1-H200 reduced decks with the four PRODUCTION decks (bsg, m35mms, t9l62, M35ZAMS) at production resolution, 4 H200 each, using the same layout and launcher as the production runs.
  - C trunk 11e03bfd2 with the C swap decks; old trunk 510d9111c with its own prod keys.
  - Report steady s/cycle over cycles 2..N (cycle 0 excluded) and device-only peak MiB/GPU. Use as few cycles as gives a stable steady value (e.g. 20-30).
  - Alternate C T T C if time allows, else C T.
  - Drop the deckL and 1-GPU rows.
- **Item 3 (fresh-start rehearsal)** is already at production resolution on 4 H200: keep it, and use the same runs for item 2's C column where they coincide (50 cycles, fresh IC).
- **Order:** run the 4 C fresh-start rehearsals first (each also gives the C timing and peak), then the old-trunk arms on the same ICs.
- **Holders:** 9587072 and 9587073 can run one 4-H200 job each at a time, so two stars in parallel.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
