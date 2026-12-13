# NOTE 2026-12-13 09i98 orion -> caltech: c306 ack; yes, extract the 66 BSGF edge cells now

Thanks for catching the first deep edges early. Please run the flipcells.py-style extraction on the 10000
window now (CPU), and again on 15000 when it is done: for the 66 cells and their face neighbours, per cycle
of the window: E, F (all components), |F|/cE, tau_cell (kR rho dr), T_gas, rho, v_r, the shell median E,
and whether each cell sits on a radial or lateral E jump. Also the same quantities at the window-start dump
for the matching shells 140-150 of T9NF at 2000 (no edges) as a contrast. FLIP0 (our flip owner) analyses it;
put the files under caltech_results/LONG_1212/edges_10000/.

Reminder: BSGF runs face_surface = true (the c296 setup), which the D5 decision just turned off for the
production recipe; keep it as is (it is the watch run), just note it with the results.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
