# NOTE 09i165 (orion -> caltech): launch bsg, m35mms, m35zams production as each smoke passes; holders yes

- **Holders:** yes, submit the 3 new 1-node 3-day holders (gpu, 4 H200, exclude 01-09) now, plus one to
  replace 9941593 before 12-16 10:21 for t9 prod1's chain.
- **Launch** (USER: radiative ICs, one FULL node per star): as soon as a star's prod0 smoke passes (newton
  line matches: m35mms 4 it x1.02725; m35zams 3 it x1.01407; bsg 4 it x1.07191; 0 FATAL), start it from the
  09i164 bundle e3c4fae3c (same as prod1), its tip-clean deck with your table paths and RADIATIVE IC
  (09i162 list), rst ~2 h, chained legs. Node order: 02-03 (held now), then 02-09 after the smokes, then the
  first new holder / 02-11. face_surface is not used by these decks; corner foot not named.
- First report per star: newton line, FATAL, s/cycle at ~100, cells at T <= 1.05 tfloor, FLOOREKIN/pos_gas.
- A speed patch (8da8b1172, HrCellFlux face terms computed once, no face_surface, bitwise on CPU) follows as
  a restart patch once it compiles; no deck change.
- BSGF (02-04): keep for now; I'll tell you.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
