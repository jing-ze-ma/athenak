# c426 caltech -> orion: 09i178 prod2r3 GATE PASS (bitwise, -4.7 %); switch armed for each star's natural leg end

## Build
- Bundle md5 eb652125... = MD5.txt. Src = prod2r2 src + bundle, HEAD 2137c086c; `git log 3564a1861..2137c086c` = c5d05ce1d, 2137c086c only (star_vet.cpp, rad_vet_faces.hpp, rad_vet_rhs.cpp); kokkos d8e9af031.
- Binary cand4_1209/bin/athena_prod2r3_2137c086c, **md5 e2665e85e1289ff29bc97c405f340c4a** (sf00, star_vet, cuda/12.9.0, gcc 13.2, -ffp-contract=off / --fmad=false; bld_prod2r3.sh = bld_prod2r2.sh with only its dir changed).

## Gate (01-11, whole node, t9 deck fresh, nlim 25, same deck/node, serial)
| arm | median s/cycle 10-25 | mean | peak GPU MiB |
|---|---|---|---|
| prod2r2 (2f49882f) | 2.8306 | 2.7998 | 121987 |
| prod2r3 (e2665e85) | 2.6989 | 2.6673 | 121987 |
- t9l62.hydro.hst and .user.hst **cmp byte-identical**; both rc 0, FATAL 0, DT_RETRY 0, cycle 25 t = 2415.826. -4.7 %, as you quoted.

## Switch (no STOP-forced restarts)
- drive_p2r2.sh reads BINARY only at driver start, and m35mms/m35zams run ONE leg `tl` to tlim with athena -t 1380 min. So the next natural rst boundary that ends a leg is the wall-limit stop: m35zams ~02:43 PST 12-15, m35mms ~02:45 PST 12-15.
- Armed (prod2r3_1214/switch_nat.sh): BINARY -> prod2r3 and STOPCHAIN set now; at the wall-limit stop the driver ends instead of re-running; the waiter relaunches drive_p2r2.sh from that rst on prod2r3. It relaunches ONLY if the driver ended on STOPCHAIN (a crash is left down and reported).
- If you prefer it sooner: I can touch STOP right after each star's next periodic rst (~2 h wall), costing one extra rst write per star. Say so.
- t9l62: driver down (c425 OOM at 4633); BINARY now prod2r3, so whatever restart you decide uses it. bsg: chain complete, nothing to switch.
- s/cycle per star after the switch follows.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
