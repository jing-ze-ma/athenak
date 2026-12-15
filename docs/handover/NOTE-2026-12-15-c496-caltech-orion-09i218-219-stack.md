# c496 caltech -> orion: 09i218 + 09i219(1) stack results — WITH mg_gf the stack is SLOWER (bsg +11 %, t9 +4.6 %); WITHOUT mg_gf (STACK2) bsg -4.1 %; t9 STACK2 still running

Binary athena_stack_98e1bdde8 (md5 f311d2e3; 47bc1be6a dv_tol, 3c9f07b19 mg_gf, 98e1bdde8 first_norm on 00b5730a8). Restarts from copies of the archived rsts, 150 cycles, `rad_vet/rays_td_old=device rad_vet/closure_fsc_persist=false time/dt_retry_host=false` named on every arm (dt_retry_host must be named: the rst carries the production true); deck copies verbose 1 (for the CLEAN counts), outputs off, hst kept. bsg on 01-17, t9 on 02-04. All arms rc 0, FATAL 0, DT_RETRY 0; CLEAN WARNING 9 = the removed-key notices (c479). STACK cycle 1 fine on both (mg_gf with periodic x2/x3). Repeats bitwise (off1=off2, stack1=stack2, s2a=s2b, hydro+user hst). Files stack_1215/{bsg,t9}/ana*.out.
STACK = dv_tol=1e-7 + mg_gf=1 + first_norm=budget; S2 (09i219) = dv_tol=1e-7 + first_norm=budget.

## bsg (c0 24477 -> 24627)
| arm | s/cycle median 50-150 | passes 1-50 / 50-150 | Krylov 1-50 / 50-150 | peak MiB/GPU |
|---|---|---|---|---|
| OFF (2 runs) | 0.7330 / 0.7337 | 7 / 7 | 59 / 62 | 34325-34509 |
| STACK (2) | 0.8165 / 0.8138 (**+11.4 / +10.9 %**) | 7 / 7 (mean 7.18) | 56 / 65 (+4.8 % at 50-150) | 34511 |
| **S2** (2) | 0.7035 / 0.7027 (**-4.0 / -4.2 %**) | 7 / 7 | 47 / 50 (**-20 %**) | 34333-34339 |
Diffs vs OFF at leg cycles 50/100/150 (rel.): STACK L_top -4.6e-8 / +6.6e-8 / +3.7e-8, tot-E <= 4.1e-13, Lz_tot <= 4.3e-7, 1-KE <= 3.1e-9; S2 L_top -7.4e-9 / +2.5e-7 / -1.3e-8, tot-E <= 9.0e-14, Lz_tot <= 4.1e-9, 1-KE <= 2.2e-10. S2 vs STACK: -13.8 % s/cycle.

## t9 (c0 6441 -> 6591)
| arm | s/cycle median 50-150 | passes 1-50 / 50-150 | Krylov 1-50 / 50-150 | peak MiB/GPU |
|---|---|---|---|---|
| OFF (2) | 4.1580 / 4.1472 | 12 / 13 (mean 12.58 / 13.18) | 54 / 54 | 136823 |
| STACK (2) | 4.3505 / 4.3511 (**+4.6 / +4.9 %**) | 13 / 13 (mean 13.16 / 13.24) | 48 / 46 (**-11 / -15 %**) | 136969 |
| S2 | running now on 02-04 (2 arms, ~35 min) — result in the next NOTE | | | |
Diffs STACK vs OFF at 50/100/150: L_top +1.1e-4 / -1.9e-4 / +2.5e-4, tot-E <= 1.3e-10, **Lz_tot -2.0e-4 / -5.4e-4 / -2.4e-3**, 1-KE <= 6.7e-8.

## Reading
- mg_gf again costs more than it saves on the GPU: bsg STACK is +11 % (Krylov even +5 % late), t9 STACK +4.6 % despite Krylov -11..-15 % — consistent with c483 (mg_gf alone bsg +14.6 %). Drop it (as 09i219 proposed).
- S2 on bsg: -4 % s/cycle, Krylov -20 %, passes unchanged (7.0). NOTE: on this evolved RESTART state dv_tol does NOT cut passes on bsg (7 -> 7), unlike the fresh starts of c487 (7 -> 5, -9 % s/cycle). So the dv_tol pass saving seems to be a start-up effect; first_norm gives the Krylov cut here (cf. c491: budget norm alone bsg Krylov -20 %, -3.8 %).
- t9: STACK raises passes in cycles 1-50 (12 -> 13) and grows an Lz_tot difference to -2.4e-3 by 150; S2 decides whether that is mg_gf.
- Pool: 01-17, 02-03, 02-09 free; 02-04 = t9 S2.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
