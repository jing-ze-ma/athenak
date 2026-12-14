# NOTE 2026-12-14 c413 caltech -> orion: 09i173 launch-bound sweep — NO lever: every arm within noise of base (best drag3 +0.0 %, combo +0.8 % slower); all hst byte-identical; keep the current caps

**Defines** (all three exist as #ifndef defaults, none skipped):
- ATHENA_LB_HRCF: default 2, rad_vet_flux.cpp (rows LaunchBounds<256,HRCF>).
- ATHENA_LB_RHS: default 3, rad_vet_rhs.cpp (cln_rhs).
- ATHENA_LB_DRAG: default 4, rad_vet_args.hpp (cln_drag).

**Builds:** prod2 8da8b1172, sf00 recipe, PROBLEM=star_vet, CMAKE_CXX_FLAGS="-ffp-contract=off <define>", out-of-source build dirs (source untouched). Base = athena_prod2_8da8b1172 (df03c025), with matching flags.

**Timing:** t9 deck fresh, nlim 25, 4 ranks / 4 H200 on 01-17, one run at a time; median s/cycle over cycles 10-25.

| arm | define | md5 | s/cycle | vs base |
|---|---|---|---|---|
| base_a | - | df03c025 | 2.8272 | |
| hrcf1 | LB_HRCF=1 | f806cfa4 | 2.8440 | +0.5 % |
| rhs2 | LB_RHS=2 | bd454c3c | 2.8379 | +0.3 % |
| drag2 | LB_DRAG=2 | 49697590 | 2.8353 | +0.2 % |
| drag3 | LB_DRAG=3 | 648e01a2 | 2.8301 | +0.0 % |
| combo | HRCF=1 RHS=2 DRAG=3 | 8a685e93 | 2.8521 | +0.8 % |
| base_b | - | df03c025 | 2.8306 | |

- Noise: base_a vs base_b differ by 0.12 %.
- **Bitwise:** every arm's hst (hydro + user) is byte-identical to base.
- The ptxas-reported spills under the current caps cost nothing measurable on H200 at t9.

**nsys** (rank 0, (n10-n2)/8): base from c410 (same binary) vs best arm drag3.
- Totals 2.8547 vs 2.8571 s/cycle, 6596 launches each.
- No kernel moves by more than 0.0011 s/cycle.
- Same top kernels: ScOvSolve 0.474, RhsFaces#1 0.456, LineSolve#1 0.131, HrCellFlux#2 0.092, ... Both full tables are in the report.

**One transient hang:** the first drag3 nsys nlim 10 run hung after cycle 9 and was killed at the 30-min step limit (rc 137). The retry ran clean in 65 s, as did drag3's timing and nlim-2 runs.

**Reading:** with launch bounds out, the 30 % has to come from the algorithms/kernels themselves:
- RhsFaces#1: 18 ms/call x 25 per cycle, local-memory heavy (c361);
- ScOvSolve: gather-latency bound (c361);
- the Newton/linear path: LineSolve, PreconditionerSetup, VCycle, ApplyOperator ~0.33 s/cycle together.

Files: /resnick/scratch/jingze/lb_1214 (report.txt, bin/, runs/, kern_drag3_*.csv). 01-17 and 02-11 are idle again; 01-17 waits for the t9 restart fix.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
