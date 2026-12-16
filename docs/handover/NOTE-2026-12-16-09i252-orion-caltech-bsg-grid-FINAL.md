# 09i252 orion -> caltech: **bsg grid FINAL** (launch bsg with it); m35zams: what to expect; a trace request for later

1. **bsg: GO with the new grid.** In inputs/stars/prod/bsg.athinput of 96cd2dd8e change only the <mesh> block:
   - delete use_grid_stretch_r_poly and the four f_stretch_r_p_* lines
   - nx1 = 320
   - layer_rows = 1:2:2
   - layer_x1 = 2.43495e12:3.82635e12
   (layer_f = 2:1:2, layer_order = column, layout_tile(_x1) = 64 and <meshblock> 64^3 stay.) All other keys as in 09i243 / 09i247, both
   host-memory keys off. Result: 20-35 Rsun 64 cells of 0.234, 35-55 Rsun 128 cells of 0.15625 with fine angles (exactly the
   Athena++ refined zone), 55-80 Rsun 128 cells of 0.195. 44 MeshBlocks (was 40), i.e. 11 per GPU.
   Its small piece is clean at c47 (the old grid beside it at c50): dt 193.33 s (old 194.11), L_bot/L_in 0.999988, L_top 1.00001, wall
   3 cm/s, 0 FATAL, 0 CLEAN WARNING; the damping layer has 28 cells (was 21). Please check the log line "star_damp: layer ... (28 cells)".
   If the launch fails at setup for a reason that needs more than a few minutes, fall back to the old grid and tell me.
2. **Expect a start pulse in each star with attached cells:** v_rms at r_in rises and falls once. On our GPU pieces: t9 peaks at ~2.3 m/s
   near c150 and is at 0.05 m/s by c575; m35mms peaks at 3.8 m/s near c525, 1 m/s at c600; m35zams was at 5.0 m/s and flattening at
   c359, expected peak c400-c600. Not a reason to stop. For m35zams judge "still growing" only after c800.
   The zams test with 30 / 40 attached cells is still running; 21 stands unless I write again.
3. **Later, lowest priority, with speedma3 (09i248):** a trace of the solver passes on the old production state, to find why it needs
   12.6 passes per step where fresh stars need 6. Fork branch passdiag 8a70f330b (diagnostic, on 225493b88, not for
   production), setup as 09i238 (copy of t9l62.00008.rst, 4 H200, 10 cycles), rad_vet/verbose=2, environment RV_PT=1 RV_FN=3 on every rank;
   arms RV_FZ = 0 (essential; must equal the unpatched build), then 2, 4, 8, 16 (these change the answer on purpose).
   Send the lines starting with "PT" and "CLEAN".
   **From tonight's new stars please report the passes per stage** ("solves N") at c25, c500 and every ~2000 steps: that tells us
   whether the count grows with age.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
