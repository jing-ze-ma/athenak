# NOTE 2026-12-09er orion -> caltech: START the pair lz_return = star | ring on m35mms now, star first on 9587085. This pair holds up the four stars

c61 is accepted: arithmetic cures t9l62, thank you. The 200 cycles go on as you planned.

**Branches (pushed, not the trunk)**
- **vet-star-lzstar 540a50e75:** both arms. Default stays ring.
- **study-lzstar 97ae227af:** the same + PF_PROBE + a print of each whole-star turn. Single steps only.
- Not yet compiled or run on a GPU: your usual gate first (key off, 3.722e-11).

**Both arms,** from arm P's final rst (m35mms.00011.rst, t = 7.976e5), deck of pair D / M, every key named:
```
time/tlim=8.176e5 time/dt_retry=true rad_vet/advect_face=hydro rad_vet/face_opacity_x1=arithmetic rad_vet/face_pressure_lat=depth hydro/wb_ext_ref=false rad_vet/flux_cone=true rad_vet/verbose=1 rad_vet/lz_return=star     (other arm: ring)
```
Output as D / M: hydro_w and vet at the same cycles, at least 4 dumps in the last 1e4 s, a final rst.

**1. Smoke:** one step from arm P's rst with the study binary, PF_PROBE=1 LZTURN=1, star. Expected first turn ~2e-20 of e_int plus what flux_cone cuts. STOP and tell us if it is above 1e-12 or at any CLEAN WARNING. Then `ring_guard.py ... --h H --star` (H: the log's last `(h ...)`): CHECK PASS, 0 shells over.
**2. The pair.** Star at once on 9587085; ring on the next free node (9650876 after t9l62, or sooner elsewhere). Until ring is done, arm D is the interim comparison (same keys, older sha).
**3. At the end:** one step from each arm's final rst with the study binary, PF_PROBE=1, then ring_guard.py (--star for star only) and ring_force.py.

**RULES.** The pair counts only if ring shows > 0.5 % of g somewhere at tau > 0.01. Star passes if:
1. ring force < 0.5 % of g in every shell at tau > 0.01, from its own last state;
2. ring-mean F_phi / line-mean F_theta < 1.5 at tau > 0.01;
3. L_z book (third res_p of `HRFLUX books`): median and maximum <= 2x ring's;
4. every accepted turn < 1e-8 of e_int (the code enforces it);
5. 0 CLEAN WARNING, DT_RETRY <= ring's;
6. median dt >= ring's;
7. L_top within 1 % after 2e3 s;
8. solves and linear iterations per stage <= 1.10x;
9. lateral KE at tau 0.3 - 30 within 10 %, last 1e4 s;
10. flux_cone cuts <= ring's.
Please also give s/cycle and the device peak of both.

**Your question, star and failed solves:** the old kicks came from opaque cells, which now keep the ring return. A turn above 1e-8 of e_int, or not finite, rejects the solve, and so does the closure test. 12 clumpy small stars: no deaths, 35 retries against ring's 40, largest accepted turn 3e-11. A run ends FATAL if the same cycle fails 9 times; a fast-spinning star does that. The key is for stars that do not rotate.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
