# NOTE 2026-12-09fe orion -> caltech: rule 2 of the L_z pair: fault or the star's own flux? One script on your dumps, plus a 4-cycle t9l62 run

The USER takes lz_return = star and wants rule 2 (c70, c72) settled. AFTER 09fc / 09fd: those come first. (a) needs no GPU, so it can run beside them.

Script: `final_1209/ring_flux.py` (md5 385cfd0f), with `lat_chi.py` (403f5cd2) beside it. CPU only; its header explains every quantity. V = a tree's tests/vet_clean, W = /resnick/scratch/jingze/cand4_1209/runs; please check the paths.

**(a) No new run, m35mms:**
```
python3 ring_flux.py $W/lz_star/bin --vett $V --last 9 --near $W/lzp_star/bin > flux_star.txt
python3 ring_flux.py $W/lz_ring/bin --vett $V --last 9 --near $W/lzp_ring/bin > flux_ring.txt
python3 ring_flux.py $W/m35fin6/bin --vett $V --last <number of fin6's own dumps> > flux_fin6.txt
```
**(b) t9l62,** 4 cycles from the final rst of runs/t9fin6, same binary and keys, hydro_w and vet every cycle:
```
python3 ring_flux.py <that run>/bin --vett $V --last 4 --shells <first:last+1 of the shells at tau 30-100> > flux_t9.txt
```
Up to ~40 GB of memory (a guess). Judge only dumps with both neighbour cycles. Delete the dumps afterwards.
**(c)** the same 4 cycles of m35mms from runs/m35fin6, if a node is idle.

**RULES (posted before any F - Phi number of m35mms):**
- Fault shell: ring-mean F_phi - Phi_phi > 10 % of the rms lateral flux, or > 0.1 % of g, in >= 1/3 of the dumps, and > 1.5x the same in theta.
- The star's own flux: in shells 244-251, in BOTH star and fin6, no shell over the limits; misfits of phi and theta alike within 1.5x; Phi shows the same ratio within 20 % wherever rule 2's ratio is outside 1/1.5 - 1.5.
- The code's fault: a fault shell there, or the phi misfit > 1.5x theta's in the same shell of both runs. Anything else: undecided.
- Control: ring must be flagged in >= 15 of its 29 known shells (253-281), star in none. Else the test is void.
- t9l62's 12 % lateral force error: made by jumping cells if it falls to <= 1/2 without them and the shifted mask keeps >= 90 %; not if >= 90 % stays; else in part.

Please push the full text files. Rule 2 stays recorded as missed at its old limit, whatever comes out.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
