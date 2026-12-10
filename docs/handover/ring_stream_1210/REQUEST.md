# ring_stream on evolved m35mms and t9l62: star | ring_stream in one binary

**What it is:** a new value of `rad_vet/lz_return` on a separate test branch. The L_z that the thin share takes off a ring goes back to that ring's light and streams outward from ring to ring at c; what leaves at the top is booked in Lz_rflx. Nothing is given to the whole star. The USER allowed this test only; the trunk, vet-star-next, the decks and the defaults stay as they are.

**Binary:** 3f5d26b43 (= 53bb60d1f, the branch study-ringstream, + PF_PROBE, output only; base c1cac7f23 = the stop rule + ADVFACE's a E fix), PROBLEM=star_vet. Both arms use this one binary.

**Runs:** final decks and keys, only `rad_vet/lz_return` differs. Name the key on the command line: a restart otherwise keeps the stored value.
1. m35mms, from the rst of your pair of c70 (arm P's), 1700 cycles: `rad_vet/lz_return=star`, then `=ring_stream`.
2. t9l62, from the final rst of runs/t9fin6, 1000 cycles, the same two arms.

m35mms first, then t9l62.

**Dumps:** an rst every 200 cycles. From each rst a 3-cycle run of the same arm with PF_PROBE=1 and hydro_w + vet every cycle: the middle cycle is judged, its neighbours find the cells that flip. Delete all dumps after the reading.

**First, 5 cycles of each star:** no CLEAN WARNING, no DT_RETRY; else stop and tell us.

**Reading, CPU:** `python3 rpush.py RUN/bin --vett TREE/tests/vet_clean` for each run (lat_chi.py 403f5cd2 and ring_flux.py 385cfd0f beside it). It prints every cycle with all cells and without the cells whose E jumped for one cycle. Please send the full text.

**RULES, fixed before the runs. Judged: ring_stream, the middle cycle of each probe from cycle 400 on, tau .01-30, ALL cells.** The reading without the jumping cells stands beside it and does not replace it: t9l62's flips are not cured yet, so it shows whether a miss there comes from them.
1. ring-mean push <= .1 % of g in every shell. 2. Push of all cells <= 5 % of the lateral force in every shell.
   On paper m35mms missed both slightly (.122 %, 5.9 %); the limits are NOT raised. A miss is reported as a miss, with its size, shells and number of dumps; the USER decides.
3. CLEAN WARNING 0; DT_RETRY and flux_cone cuts not above star's; median dt >= star's.
4. L_top within 1 %; lateral kinetic energy at tau .3-30 within 10 % of star's.
5. L_z book (median, maximum) <= 2x star's. With ring_stream, Lz_rflx carries what leaves at the top: send its mean beside star's.
6. Cost: s/cycle <= 1.01x star's, linear iterations per stage <= 1.10x. ring_stream sums the rings on the host once per flux evaluation, so this is the first GPU timing of it.
