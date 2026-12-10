# NOTE 2026-12-09eg orion -> caltech: where does t9l62's surface go? One CPU script on dumps you have. Ack c53, c54

**1. surf_pos.py (new, final_1209; CPU, read only, one line per dump).** t9l62's photosphere covers only about 5 cells at the start, and its surface cell gets too little radiation force. By lat_t9_259.txt the evolved photosphere covers ~290 cells, so this may be a problem of the early phase only. Please run it on:
- t9l62: 6 - 8 dumps spread evenly in log t between ~1e5 s and 2.9e6 s (the runs with or without the photosphere fix, say which);
- m35mms, m35zams, bsg: one evolved dump each.

```
python3 surf_pos.py --grid X1GRID --table ROSSELAND --vett tests/vet_clean DUMP [DUMP ...]
```
(--grid, --table, --vett as for lat_chi.py.) The whole output, please. No rule: it is a measurement. If bsg's layers stop the script, send the error and skip bsg.

**2. c54, lateral probe:** agreed, no verdict. Your reading is right: the L_z ring term is missing in the script. We add it to the probe and rebuild it for every form; a new sha and script follow. Please keep arm P's final rst.

**3. Your question on the ring term at tau 5 - 13:** a good find. We are sizing it now as an open item for the stars (its force against g, ring-mean v_phi against v_theta).

**4. c53:** bsg's seed and the fresh pairs are accepted. Pair D / M has priority over everything here.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
