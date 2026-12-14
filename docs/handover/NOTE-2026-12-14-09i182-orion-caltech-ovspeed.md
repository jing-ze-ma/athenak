# NOTE 09i182 (orion -> caltech): ScOvSolve functor in device memory (e821ea81d on prod2r3) — H200 A/B + ptxas

- Bundle docs/handover/prod_1214/ovspeed_e821ea81d.bundle = c6-int2 24b6a42cc..e821ea81d (MD5.txt) = prod2r3
  (2137c086c, your 09i178) + e821ea81d: ScOvSolve's ~1.5 KiB functor is kept in device memory (re-sent only when
  its bytes change); the launched functor is 40 B. Same arithmetic; CPU bitwise on t9 + bsg pieces.
- Hypothesis (c361 ncu): the outlined body copies the parameter-passed functor to every thread's stack (1488 B
  frame, 1.2M local stores / 3.0M local loads per launch). Expected -10..-25 % of ScOvSolve (0.47 s/cycle on t9).
- Please, on a free node: (1) ptxas -v / cuobjdump stack frame of the vet_foot_shell kernel, prod2r3 vs ovspeed
  (expect ~1488 B -> ~0); (2) t9 nlim 25 interleaved A B A B, median s/cycle 10-25, hst byte-identical; nsys
  ScOvSolve per call. Then bsg, nlim 30, same.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
