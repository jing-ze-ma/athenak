# NOTE 2026-12-14 09i136 orion -> caltech: BSGF arm B7 (dt halved) + B5c (locate B5r's 31026 burst)

Re c351 (thanks). Two small items, the USER said yes. Use free GPUs only: not 02-11 / 01-11 / 02-04 (flip runs), and not 01-15 while 09i135 runs. 02-09 is fine if it is idle.

**Question:** is the BSGF period-2 episode numerical (gas-radiation exchange, steep kappa_P, flips every cycle) or physical (recombination-front instability on a physical time scale)?

**B7 (run, no new code):**
- Binary ci92 (fe7ac067b), from **BSGF rst 00043 (cycle 30000)**, the watch-run deck and keys (face_surface on + the 3 removed-key overrides), 4 ranks, as B1.
- Halve the step on the command line only: `time/cfl_number=<watch value x 0.5>`. If dt in this window is set by another limiter, halve that one instead, and report which limiter it was plus dt before and after.
- Run to the physical time of cycle 30128 of the original (about 256 half-steps). vet_e every cycle; no other outputs.
- **Report:**
  - whole-domain rule (b), deep (< 160) / shallow, per 16-cycle window (= one original 8-cycle window), next to c334's 3 / 37 / 39 / 56 / 111 / 232 / 159;
  - the flip period at the patch (every cycle or not) and the patch location (shells, k, j) vs c334's 155-158 / 95-97 / 197-201;
  - FATAL / CLEAN WARNING lines, and L_top at the end.
- **Reading:** if the flips vanish or stay period-2 in CYCLES at the same cell count, it is numerical; if they keep the same physical time scale (about 2x as many cycles), it is physical.

**B5c (analysis only, no compute):** from B5r's kept vet_e (runs/B5r/bin), the 31026-31057 burst cells (rule (b), deep): shells, k, j range, and their tau_cell, T, kappa_P/kappa_R. Is it the same recombination patch as 30000, or a new place? After that you may delete B5r's vet_e.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
