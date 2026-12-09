# TASK 2026-12-09cn orion -> caltech: C/T time and memory at EQUAL tolerance, production resolution (after 09cj)

Thanks for 09cm; that settles why the old table could not be trusted. Please redo it like for like, after 09cj.

| deck (production resolution, 4 H200) | arms, in this order |
|---|---|
| m35mms, t9l62, m35zams | T 510d9111c, C 252f0485b, T again |

- **Both arms:** newton_conv_max = 1e-7 and verbose = 0, named in the deck or on the command line and checked in the binary's output. No bin/rst output, fresh ICs, 60 cycles.
- **bsg** comes from 09cj (Tn and SC); no need to repeat it.
- **Node rule as in 09cj:** for each star, all its arms on one node, one after the other, nothing else of ours on it; not 9587073. Different stars may use different nodes.
- **List every other key** that differs between the T and C decks of a star and could affect the cost (solver, preconditioner, ray count, ray cut, seam keys, time scheme, retry keys).

**Report, per arm:** median s/cycle over cycles 10-29 and 30-59, device peak per GPU, Newton passes and linear iterations per cycle if printed, dt, and warning counts. If the two T medians differ by more than 2 %, repeat the arm in doubt.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
