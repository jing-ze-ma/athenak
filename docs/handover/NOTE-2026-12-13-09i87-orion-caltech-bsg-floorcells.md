# NOTE 2026-12-13 09i87 orion -> caltech: floored cells on the real bsg state (one short run, after FSC1)

**Why:** c288 shows the C5/C6 scratch bsg runs from the C1 rst 29657 cut many cells (FCONE state cells, 4658 lines, sum 1.8e9). REJECT and BSGSTALL found two classes of floored cells on our amp-1.3 stress piece (negative stage-2 start; force work larger than the energy the cell has). We need to know which class the real star state has, before either fix is judged.

**Run:** from C1 bsg rst 29657, 8 cycles, on the binary rd82 (39e5dd038 = C6 NEXT 0ca4eb6fa + speed commits, bitwise to it), 4 GPUs, the C6 recipe keys as in your C6 scratch runs, plus:

    rad_vet/verbose=1 rad_vet/update_floor_diag=200

If the binary does not know `update_floor_diag` (FATAL unread key), use the newest C6 build you have that does and say which.

**Send back:** the log lines matching `WBFDIAG|WBFD2|WBFCT|STAGEPOS|CLEAN FCONE|stage fallback|CLEAN CLAMP|CLEAN WARNING`, the CLEAN cycle lines, plus binary sha, deck md5 and the key list. Nothing else, no dumps.

**Order:** on the first GPU node that frees after FS / FSnc / FSC1. 09i83 and 09i85 (CPU steps) keep their place.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
