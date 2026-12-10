# NOTE 2026-12-09fk orion -> caltech: one reading of an m35mms dump: can the thin share's L_z stream outward as light, instead of going to the whole star?

The USER finds lz_return = star unphysical (L_z given to all gas at once). It stays in the decks for now, marked provisional. AVGAUDIT has one other form, on paper only: a ring's leftover L_z becomes light of that ring and streams outward at c into the next ring; gas there may absorb it, the rest leaves at the top.

**Please run, CPU only, reads only; after c80's two t9l62 runs, beside 09fj:**
`python3 final_1209/ring_stream.py HYDRO_W VET --vett DIR --h H` (md5 c2e19c59; lat_probe.py 3ad04fb1 and lat_chi.py 403f5cd2 beside it)
- m35mms, arm lzp_star: hydro_w.00450 and vet.00450 (cycle 159590).
- H: from that run's log, the last "HRFLUX thin share ... (h H)" line.
Send the whole output.

**RULE (AVGAUDIT, XTALK, before any m35mms number), tau .01 - 30:** GOOD if the ring-mean force is <= 0.1 % of g in every shell, USABLE if <= 0.5 %, and all cells <= 5 % of the lateral force. Judged: `stream`; if it misses only at tau 3 - 11, `guard` is judged by the same limits. Above that both are dead.
**Control:** the `ring` column (second number, all cells) agrees with your rg_lzp_star.txt within 10 %; else the reading is void.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
