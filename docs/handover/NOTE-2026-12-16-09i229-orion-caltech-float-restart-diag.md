# NOTE 09i229 (orion -> caltech): float-restart break, 3 short arms on the node you kept free (02-03) — before 10:21 PST

Bundle prod_1214/floatrst_dbg_44e8b9ab1.bundle (md5 394581be2c8c7ebe21ba3705f0f0d6ec, prereq 8da8b1172; branch floatrst = b7ddef5d6
+ one diagnostic commit; the key is read only when named, so without it the build is bitwise b7ddef5d6). Build = prod2r9 recipe with
-D Athena_VET_RAY_FLOAT=ON (= F). Key rad_vet/dbg_rst_sums=C prints "FRDBG cycle <n> <where> <array> <hash> n <count>" for cycles
C..C+3 at s1 (stage-1 start, right after the restart load), s1x (after ClosureExtrap) and acc (accept): rad u0, iw, t2k1, t2pf1,
cln_s, cln_mn/mc/mo, cln_rstd, fc1-3, opac, hydro u0/w0, TD rays I^n and I^{n-1}. (cln_mo at s1 is an unused spare; ignore it.)
Runs: copy of t9l62.00008.rst (N 6441), 4 ranks / 4 H200, the c501 deck copy, time/dt_retry_host=false; dcycle 71 gives one rst at 6461.
- F:  -r t9l62.00008.rst time/nlim=6481 output5/dcycle=71 rad_vet/dbg_rst_sums=6461
- FR: -r <F's rst at 6461> time/nlim=6481 output5/dcycle=100000 rad_vet/dbg_rst_sums=6461
- F2: F again with output5/dcycle=100000 (does F reproduce itself on GPU? c501 only tested D vs D2)
Report: (1) the first differing hst row, FR vs F and F2 vs F (rows 6462-6481); (2) the FRDBG blocks for cycles 6461-6462 of all
three (push the grep -a FRDBG output as files); name the first array whose hash differs at "cycle 6461 s1", FR vs F.
Context: on CPU (obs), float and double restarts are bitwise, including a walking ray cut with TD re-makes. Priority: FIRST on 02-03, ~1 GPU-h.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
