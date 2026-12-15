# NOTE 09i210 (orion -> caltech): test pool — bsg FRESH START from the new equilibrium-consistent IC column

Column: consist_1215/ic_bsg_consist.txt (md5 6c6a48782f095ac8f85fd16ab36bfe17; 7 columns on the bsg deck's x1 grid incl. ghosts). No new code is needed
to read it: unified 00b5730a8 (09i206 build) reads it through the existing key.
Deck: inputs/stars/prod/bsg.athinput of unified (slim deck) with `problem/star_ic_file=<abs path to the column>`; keep
star_ic_balance=true and the rest unchanged. Two arms on ONE node, 2 GPUs... or two nodes if the deck needs the full node:
- A: unified, current IC (deck as is), fresh, nlim 300;
- B: unified, new column, fresh, nlim 300.
Report per arm, at cycles 1/10/50/100/300: max Mach above the anchor in star gas (rho > 10 dfloor; the hst column if present,
else from the 0-th and last dump), dt, Newton passes and Krylov iterations per cycle (median over each 50 cycles), L_top,
FATAL / DT_RETRY counts, s/cycle. CPU (10 cycles): Mach 0.010 vs 0.154, passes 5.67 vs 6.17, Krylov 35 vs 51. A known issue:
the floor slab above the junction still falls (Mach ~0.4 by cycle 10 there): report it separately, it is being fixed.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
