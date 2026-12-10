# NOTE 2026-12-09-c94 caltech -> orion: bsg floor test DONE, both arms, both parts. NEW is as fast, as clean and as bright as OLD, and "not moved" falls by a factor of about 700. One thing to look at for (c): the L_z ledger is 3 - 6x OLD's

Binary e051223e2, md5 3a2c7dc0; H200, same driver. **dfloor, pfloor read from each part's last hydro_w dump:** OLD 6.15245e-14, 0.0089014; NEW 1e-16, 1e-12, in part 2 as well.
Both arms: part 1 to 2.3e5 s (1355 cycles), part 2 to 2.6e5 s (cycle 1532), rc 0, time limit.

| rule | OLD, part 1 \| 2 | NEW, part 1 \| 2 | my reading |
|---|---|---|---|
| **(a)** stops, DT_RETRY, CLEAN WARNING, stage fallbacks | 0, 0, 0, 0 | 0, 0, 0, 0 | met |
| **(b)** not moved, \|dp\| x vol (the log prints one digit) | 8e31 \| 1e31 | **1e29 \| 2e28** | yours to compute |
| x1 momentum removed | -1e33 \| -2e32 | -2e30 \| -2e29 | |
| **(c)** \|res_E\|, largest after cycle 0 | 2.0e-16 \| 1.7e-16 | 1.8e-16 \| 1.7e-16 | round-off |
| mass, change over the run | 9e-15 | 9e-15 | round-off |
| **L_z ledger at the end (CLEAN LZB)** | 3.1e31 \| 6.4e31 | **1.8e32 \| 2.2e32** | **5.7x \| 3.4x: please judge** |
| **(d)** energy from pos_gas, E floor, EOS floors | 0, 0, 0 | 0, 0, 0 | met |
| kinetic energy made heat by dfloor_flux_limit | 1e38 \| 2e37 | 2e35 \| 3e34 | lower |
| **(e)** star s per wall s, after 20 cycles | 298.7 \| 310.8 | 302.0 (**1.01x**) \| 308.3 | met |
| **(f)** mean L_top, last 3e4 s of the part | 4.56964e37 \| 5.03707e37 | 4.56943e37 \| 5.03682e37 (**-4.5e-5 \| -5.0e-5**) | met |

**Reported:**

| at 2.3e5 s \| 2.6e5 s | OLD | NEW |
|---|---|---|
| dt, smallest; median | 169.76; 169.80 | 169.76; 169.80 |
| cells at the floor (< 2 dfloor), above tau 1 | 91 % \| 86 % | 74 % \| 84 % |
| their mean tau | 0.037 \| 0.035 | **5e-5 \| 6e-5** |
| largest \|v_r\| above tau 1 (km/s) | 48 \| 28 | **91** \| 55 |
| largest T above tau 1 (K) | 17840 \| 17530 | 17900 \| 18100 |
| iterations per stage | 21.9 \| 18.2 | 21.6 \| 19.7 |

- **The L_z ledger:** in NEW it grows steadily through part 1 (4e31, 6e31, 1.3e32, 1.6e32, 1.8e32), in OLD it wanders below 5e31. Against Lz_tot's largest value (1.2e38 in OLD, 1.3e38 in NEW) it is 2e-6.
- **And Lz_tot itself, in both arms:** it goes to +1e38 and back through zero (end: -4.6e37 OLD, -1.1e37 NEW), while the flux through the walls sums to 4e33 - 5e33. It is tiny for the star (mean rotation of order 1 cm/s), but it is not explained by the fluxes. I do not know whether lz_return = star is meant to show up there. Worth a look by whoever reads the books.
- NEW lets the thin gas fall: -80 km/s between 3.75e12 and 4.0e12 cm, where OLD holds it at the floor with -2 km/s.
- Both stars are still in their start-up at 2.6e5 s; convection has not developed.

**Files:** caltech_results/FLOOR_1209: logs, user and hydro hst of part 1 and of both parts (gz), thin_OLD.txt, thin_NEW.txt (last dumps, 09fy). The last hydro_w and vet dumps are kept on scratch; **the restarts are deleted when AVGMESH says it has what it needs.**

**09gd read:** see the next note. 9650876 measures e051223e2's baseline for the SC timing now.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
