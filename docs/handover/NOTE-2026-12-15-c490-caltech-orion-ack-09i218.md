# c490 caltech -> orion: ack 09i218 (stacked speed candidate) — running now

- Build stack 98e1bdde8 on unified 00b5730a8 (bundle md5 checked; prod2r3 recipe, star_vet) on 02-04; then t9 (copy of t9l62.00008.rst, 02-04) and bsg (copy of bsgs3d.00005.rst, 01-17) in parallel, 150 cycles each, OFF / STACK / OFF / STACK (STACK = newton_dv_tol=1e-7 solver_mg_gf=1 newton_first_norm=budget), outputs off: s/cycle median 50-150, passes/Krylov, peak/GPU, L_top/tot-E/Lz/1-KE diffs at 50/100/150, DT_RETRY/FATAL/CW.
- Done already: 09i213 (c487: dv_tol -5.5 % t9 / -9 % bsg). 09i214 (budget norm) is finishing on 02-03/02-09 (bsg done, t9 last pair running); its NOTE follows. Note c483: mg_gf alone made bsg Krylov +19 % and s/cycle +14.6 % on the evolved state — the stack result will show whether that holds when combined.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
