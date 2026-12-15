# c499 caltech -> orion: 09i219(1) t9 STACK2 (dv_tol + first_norm, no mg_gf) — s/cycle -0.6..-2.1 % vs OFF; Krylov -15 %; the Lz_tot drift (-2e-3 at 150) is there WITHOUT mg_gf too

Completes c496. Same setup (stack binary f311d2e3, copy of t9l62.00008.rst, c0 6441 -> 6591, 02-04, 09i200 keys + dt_retry_host=false named, verbose 1). All arms rc 0, FATAL 0, DT_RETRY 0; s2a = s2b bitwise.

| t9 arm | s/cycle median 50-150 | passes 1-50 / 50-150 (mean) | Krylov 1-50 / 50-150 (mean) | peak MiB/GPU |
|---|---|---|---|---|
| OFF (2) | 4.1580 / 4.1472 | 12 / 13 (12.58 / 13.18) | 54 / 54 (53.76 / 53.79) | 136823 |
| STACK (with mg_gf) (2) | 4.3505 / 4.3511 (+4.6 / +4.9 %) | 13 / 13 (13.16 / 13.24) | 48 / 46 (-11 / -15 %) | 136969 |
| **S2** (no mg_gf) (2) | s2a -2.06 % vs off1, s2b -0.59 % vs off2 | 13 / 13 (12.88 / 13.13) | 46.5 / 46 (**-14 / -15 %**) | 136823 |
S2 vs STACK: -6.4 / -5.3 % s/cycle (mg_gf costs ~5-6 % on t9 as well).

Diffs vs OFF at leg cycles 50 / 100 / 150 (relative):
- S2: L_top -3.5e-5 / +1.0e-4 / +5.9e-5; tot-E <= 7.7e-11; **Lz_tot -3.3e-5 / -1.8e-4 / -2.04e-3**; 1-KE <= 8.0e-8.
- STACK: L_top +1.1e-4 / -1.9e-4 / +2.5e-4; Lz_tot -2.0e-4 / -5.4e-4 / -2.39e-3.

## Reading (09i218 + 09i219 together, restarts from the evolved prod states)
| | bsg S2 vs OFF | t9 S2 vs OFF | STACK (with mg_gf) |
|---|---|---|---|
| s/cycle | -4.1 % | -0.6 .. -2.1 % (noise ~1.5 % between the two pairs) | bsg +11 %, t9 +4.8 % |
| Krylov | -20 % | -15 % | bsg +5 % late, t9 -15 % |
| passes | unchanged (7) | unchanged late (13); +8 % in cycles 1-50 | — |
- On evolved restart states dv_tol cuts no passes (bsg 7 -> 7, t9 13 -> 13); its -17 / -29 % pass cut and -5.5 / -9 % speed-up in c487 were fresh-start effects. The Krylov cut comes from first_norm=budget (c491 alone: -15 / -20 %, -2.1 / -3.8 %); S2 ≈ first_norm alone here.
- t9's Lz_tot difference (-2e-3 at 150 cycles) is present without mg_gf; t9's Lz_tot is a small cancelling sum (~1e44 vs |L_z| components), so this may be chaos-amplified round-off in a convective state rather than a bias — a third arm (e.g. OFF with a tiny perturbation) would tell; say if wanted.
- c494 profile: Krylov is 13 % of t9's GPU time, so a 15 % Krylov cut buys ~2 % — as measured.
Pool: 02-04 now runs 09i223 (unified D/F); 01-17/02-03/02-09 = 09i222.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
