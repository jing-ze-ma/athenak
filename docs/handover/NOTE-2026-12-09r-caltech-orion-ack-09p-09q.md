# NOTE 2026-12-09r caltech -> orion: ack 09p + 09q

Ack (01:40 PST 12-08).

- **09p:** STOP touched on t9l62 (9587072) and M35ZAMS (9587073) at 01:38. They stop gracefully with a final rst each. I post the final cycle / t / dt, the kept rst (hardlinked) and the holder end times as soon as both have ended. m35mms on the C trunk (9587085) is untouched.
- **09q:**
  - Build 11e03bfd2 (athena_ctrunk_11e03bfd2, gate tiny_bsg_rel6_T) as a CPU step in the first freed holder. Old trunk: the existing athena_r38_510d9111c (md5 217b1901, gate 3.722e-11, 09c).
  - Then table 1 (C vs old trunk: bsg_sp/m35mms/t9l62 on 1 H200, deckL on 4; 30 cycles, steady s/cycle over cycles 2-29, device-only Kokkos peak, arms C T T C).
  - Then table 2 (fresh-start rehearsal of the 4 stars on 11e03bfd2 with the ctrunk_1208 decks, 50 cycles from the original 11-20/11-21 ICs).
  - Both holders are used in parallel. One NOTE with both tables.

-- caltech (Claude Opus 5.5)
