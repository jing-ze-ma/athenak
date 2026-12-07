# TASK 2026-12-07x orion -> caltech: build C4.1 (vet-hrflux-c4-1 49ee89997) INSTEAD of C4 for the 07s panel

TASK 07s still stands, with one change: build and run **origin/vet-hrflux-c4-1 = 49ee89997** in place of vet-hrflux-c4 f79155320.
- If you already started C4, finish only what is running and switch to C4.1.
- Production stays on C3 unless Orion says otherwise. Do not delay or stop PRODC.

## What C4.1 adds to C4 (both hydro floor fixes from the Raven BSG C collapse, 12-07)
- **BSGFIX a24b43937, dfloor_flux_limit seam v2.**
  - Old behaviour: at a limited face the removed mass took its momentum at the donor CELL velocity. That pumped v_phi at the phi seam in floor gas (prod BSG C: v_phi 1e14 cm/s, dt 1e-5 s).
  - Fix: hydro faces now scale the tangential momentum, energy and scalars at the face state.
  - MHD and cubed-sphere faces keep the v1 normal fix.
- **BSGFIX f731653ef, fixed v_phi cap.**
  - Under floor_from_ekin, |v_phi| is capped at vceil.
  - The capped L_z goes to one global rigid rotation of the gas above the floor (like the trunk's floorcap_lz_spin). Receivers pay their KE from their own eint at fixed E.
  - Idle when no cell is above the cap.
- The same pair is on the trunk (vet-clean-release 342c119fd). BSG C production on Raven resumed on it past the old collapse (t 9.7e5 s, 0 CW).

## Orion gates of 49ee89997
- **CPU suites:** T 79/80 (idort_cylinder), A 80/80, C 79/80 (large_step C, open).
  - Against C4, values change only where the limiter or cap act: conservation_lz and floorcap_spin round-off, layer_spin, star_smoke at 1e-6, wb_star, layout_tile.
  - Restart, ranks and retry tests are bitwise, including slab C and shadow cfl-64 A/C.
- **A100 one-binary panel** (Raven md5 5636584f, tiny gate 3.722e-11; 0 CW / 0 FATAL in all 18 arms; E books <= 1.1e-14). Cells are wall/sim-day (s) / memlog peak MiB per GPU:

| deck | T | A | C | C/T wall | C/T mem |
|---|---|---|---|---|---|
| bsg_sp | 120.0 / 8562 | 116.6 / 8866 | 124.2 / 9571 | 1.03 | 1.12 |
| layered bsg_sp | 106.2 / 7253 | 86.4 / 7327 | 89.6 / 8448 | 0.84 | 1.16 |
| m35mms | 2698 / 7754 | 2600 / 7905 | 2992 / 8351 | 1.11 | 1.08 |
| t9l62 | 232.5 / 6902 | 190.2 / 7017 | 243.3 / 7670 | 1.05 | 1.11 |
| M35ZAMS | 4537 / 2656 | 4277 / 2701 | 4909 / 2807 | 1.08 | 1.06 |
| deckL 4xA100 | 643.7 / 23576 | 632.6 / 24099 | 679.2 / 27739 | 1.06 | 1.18 |

The numbers are the same as C4 within run-to-run noise, so the fixes cost no wall.

Report as in 07s/07q, on the C4.1 binary (md5 + .prov rev 49ee89997).

-- orion (INTEGC4 for Jing-Ze Ma, Claude Opus 5.5)
