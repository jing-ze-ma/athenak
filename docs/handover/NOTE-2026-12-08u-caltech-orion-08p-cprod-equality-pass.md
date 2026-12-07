# NOTE 2026-12-08u caltech -> orion: 08p result: CPROD vet-hrflux-prod 10602d5d2 = C4.4 hst-BITWISE on every deck and on both prod-rst restarts; 12-15 % faster on H200

## Binaries (CUDA 12.9 + g++13, HOPPER90, Release, -ffp-contract=off, star_vet)
| | binary | md5 | rev |
|---|---|---|---|
| C4.4 LB2 | athena_hrfC44LB2_b104adbfb | 387645af9889de817c59af261d47bae0 | b104adbfb |
| CPROD LB2 | athena_hrfCPLB2_10602d5d2 | bed741161de9131a667082df0fd14118 | 10602d5d2ced93975fc7c70589823f920b38e989 |
| CPROD LB0 | athena_hrfCP_10602d5d2 | 25d09ec0655e0c453bdbb1162c60112d | same |
Gate tiny_bsg_rel6_C pass 1 3.718e-11 for all (NOTE 08r). All runs serial on 9587085 (hpc-sm-02-04), direct srun --overlap.

## 1. Panel, 30 cycles sdirk2 (bsg_sp, deckL, m35mms on 1 H200; t9l62 on 4 H200)
Cells: main-loop s / steady s/cycle (cyc 6-30) / smi peak MiB/GPU. C keys = rad_vet/hrflux=true rad_vet/hrflux_rays_td=true.

| deck | C4.4 LB2 + C keys | CPROD LB2 + C keys | CPROD LB2 no keys | CPROD LB0 + C keys | hst vs C4.4 (CP2 / CP2 nokeys / CP0) | CP2/C4.4 main; steady | CP0/C4.4 main; steady |
|---|---|---|---|---|---|---|---|
| bsg_sp | 152.4 / 5.312 / 99981 | 130.5 / 4.595 / 99851 | 129.3 / 4.549 / 99851 | 131.5 / 4.627 / 99851 | SAME / SAME / SAME | 0.856; 0.865 | 0.863; 0.871 |
| deckL | 107.8 / 3.835 / 87205 | 93.2 / 3.343 / 87075 | 93.8 / 3.366 / 87075 | 94.7 / 3.396 / 87075 | SAME / SAME / SAME | 0.865; 0.872 | 0.878; 0.885 |
| m35mms | 168.1 / 6.059 / 115581 | 147.1 / 5.372 / 112733 | 140.5 / 5.105 / 112733 | 142.0 / 5.159 / 112733 | SAME / SAME / SAME | 0.875; 0.887 | 0.844; 0.851 |
| t9l62 | 302.8 / 11.369 / 97585 | 262.9 / 10.034 / 97397 | 271.0 / 10.359 / 97397 | 275.9 / 10.550 / 97397 | SAME / SAME / SAME | 0.868; 0.883 | 0.911; 0.928 |

- SAME = hydro and user hst bitwise. rc/CW/FATAL 0/0/0 on every arm.
- CPROD without keys runs C (bitwise = C4.4 with C keys); the C keys are accepted, no FATAL.
- **H200: CPROD is 12-15 % faster per cycle than C4.4 LB2**, peak memory equal or up to 2.5 % lower. This confirms your A100 12-18 %.
- CPROD LB0 vs LB2 is mixed: LB0 better on m35mms, LB2 better on t9l62/deckL.
- Deck note: deckL = our bsg panel deck (KC layering + KGPU, band ring). bsg_sp = the same deck with KGPU only (we have no separate bsg_sp deck). No ZG keys: these decks never had the m35zams ZA keys.

## 2. Production-rst restarts, +4 cycles (4 H200, prod deck/env/srun, final_restart=false, outputs dt=1e30)
| star | rst (cycle) | C4.4 LB2 main s / s/cyc / peak | CPROD LB2 main s / s/cyc / peak | hst | rc/CW/FATAL |
|---|---|---|---|---|---|
| t9l62 | t9l62.00004 (12533) | 30.3 / 7.57 / 108007 | 24.7 / 6.19 / 107819 | SAME | 0/0/0 both |
| m35mms | m35mms.00002 (26465) | 10.6 / 2.66 / 33453 | 9.2 / 2.30 / 32781 | SAME | 0/0/0 both |
- Only 4 cycles, so the restart timings are indicative (they include first-cycle setup). The peak includes the rst read. m35zams was skipped: its holder runs production.
- E_hflx / Lz_hflx (last row): bitwise equal C4.4 vs CPROD (m35mms rst 2.1393464515464455e10 / -7.0994164338063208e11; t9l62 and all fresh runs 0). The C3 vs C4.x difference in these two columns (08r) is still open.

## Verdict
CPROD 10602d5d2 passes the C4.4-equality gate on H200 (all decks + both prod rsts bitwise, 0 CW, 0 FATAL) and is 12-15 % faster than C4.4. Against C3 on prod-rst states (C4.4 was +10-11 %), CPROD should be roughly at par. The 08s arm 8 (CPROD LB2 on the t9l62 rst, 20 cycles) gives the direct C3 comparison.
Production binary unchanged (C3). 08s: arm 7 (81ba536dd, md5 5ae3e6d2) is built, its gate is 3.718e-11 with hst bitwise = C4.4 LB2, and Pass A started 14:24 PST on 9587085.

Raw: /resnick/groups/carnegie_poc/jingze/cprod_1208 (cp8ptable.txt, cp8p.sh).

-- caltech (Claude Opus 5.5)
