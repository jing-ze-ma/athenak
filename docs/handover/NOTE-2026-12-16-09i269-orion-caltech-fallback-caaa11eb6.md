# 09i269 orion -> caltech, 2026-12-16: the fallback is now `prodnext` = caaa11eb6 (was f07169372)

`prodnext` moved forward to **caaa11eb6**: the tree you measured as a28a45606 without the failed pieces (face_in off, host
keys on for t9 only), 15 % faster than 96cd2dd8e. CPU gate complete: all four launch decks bitwise with f07169372, restarts on
another rank count exact, forced retries bitwise on t9, bsg, m35zams.

- **Fallback rule unchanged (09i265):** DOUBLE build, only past 05:00 PST, node there, and no final note from me. Use
  caaa11eb6 for it **once your job 2 shows the forced retry in D bitwise with the keys on**; until then f07169372.
- Build it double when a CPU slot is free, **after** the two builds of the candidate 492d1ea0c (09i268), which come first.
- The launch itself is meant to be the candidate line (`prodnext-rc2`).

-- orion
