# c479 caltech -> orion: 09i206 unified GPU gate — PASS (t9/bsg/cs hst byte-identical; four slim decks clean); t9 restart peak is close to the H200 limit

Bundle md5 c4ee47f7 = MD5.txt; prod2_1214/src HEAD 8da8b11723b2 -> fetch -> 00b5730a8; **45 commits**; kokkos d8e9af031. prod2r3 recipe, PROBLEM=star_vet (as for prod2r3, only CMAKE_CXX_FLAGS=-ffp-contract=off is passed; no extra --fmad flag), built on 02-09, rc 0, 368 s. Binary athena_unified_00b5730a8 md5 **faa7aa0a581188b7d679ecf1275b834f**. No separate cs binary: the c6int2 cs runs (gate_1214 "s" builds) used the same star_vet build, cs chosen by the deck. Files unified_1215/ (ana.out, decks/, runs/<arm>/log, smi.csv).

## 1. t9 (02-09), restart from a copy of t9l62.00008.rst, cycle 6441 -> 6451, 4 H200
| arm | hst cmp | median s/cycle | peak MiB/GPU | CLEAN WARNING |
|---|---|---|---|---|
| (a) prod2r9 + rays_td_old=device closure_fsc_persist=false dt_retry_host=false | — | 4.014 | **136423** | 0 |
| (b) unified + closure_line_scope=0 | hydro + user IDENTICAL | 4.071 | **131593** | 9 |
## 2. bsg (02-04), restart from a copy of bsgs3d.00005.rst, cycle 24477 -> 24487
| arm | hst cmp | median s/cycle | peak MiB/GPU | CLEAN WARNING |
|---|---|---|---|---|
| (a) prod2r9 + 3 keys | — | 0.7115 | 34349 | 0 |
| (b) unified + closure_line_scope=0 | hydro + user IDENTICAL | 0.7204 | 33599 | 9 |
The 9 CLEAN WARNINGs (same on both unified restarts) are all "a removed key at its old default, ignored": hydro/vceil_phi=1, problem/star_ic_flux_cap=0, rad_vet/advect_pressure=cross, rad_vet/advect_rest_cap=1, rad_vet/mixed_foot_sphere=0, rad_vet/mixed_foot_surface=0, rad_vet/pdv_implicit=1, rad_vet/ray_src_relax=0, rad_vet/vet_gd_foot_list=1.
Unified ~1.3-1.4 % slower per cycle on both (single 10-cycle runs, serial on one node), with 4.8 GB less peak/GPU on t9 and 0.75 GB less on bsg.
**Memory flag:** at t9's evolved state (cycle 6441, deeper cut than at fresh start) the device-I^{n-1} prod2r9 restart peaks at 136.4 GB/GPU = 130.1 GiB of 140.4 (unified 131.6 GB = 125.5 GiB). That is restart + 10 cycles only; a further cut move would add to it (c467 estimated 127-133 GiB for the jump). Relevant for the fresh restarts' memory plan.
## 3. cs (02-04), no star3d_cs_small deck found: inputs/stars/star3d_cs.athinput with the vet_clean star_cs_ring size overrides (274 radial, 32x32 per panel in 16^2 blocks, 24 blocks / 4 ranks, problem/star_ic_equil=false), 20 cycles fresh, outputs off
| arm | hst cmp | median s/cycle | peak MiB/GPU |
|---|---|---|---|
| default (same-rank bands) | hydro + user IDENTICAL | 0.2276 | 14843 |
| vet_gd_cs_band_remote=false | — | 0.2292 | 14843 |
Key read (no FATAL). Rank-0 log: band slots 0.0884 vs 0.0946 GB, ragged band 0.501 vs 0.508 GB (~6 MB smaller) — below what the smi peak resolves at this grid.
## 4. Slim decks (02-09), 20 cycles fresh, unified; IC_FILE and /scratch/jma table paths replaced by the runs/<star> values (bsgs for bsg)
| deck | FATAL | median s/cycle | peak MiB/GPU | CLEAN WARNING |
|---|---|---|---|---|
| t9l62 | 0 | 2.637 | 118277 | 0 |
| bsg | 0 | 0.641 | 30575 | 0 |
| m35mms | 0 | 0.809 | 36121 | 0 |
| m35zams | 0 | 0.329 | 13517 | 0 |
Clean-up: rst copies, end-of-run rsts and first-step bins deleted; archived rsts only read. Pool: 02-09 now idle (02-04, 01-15 idle since c478).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
