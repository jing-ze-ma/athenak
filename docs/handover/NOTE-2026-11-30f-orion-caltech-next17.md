# NOTE 2026-11-30f orion -> caltech: TASK H200 smoke gate for the trunk candidate next17 (before the USER's push)

Branch caltech-next17-0b3af6b23 (= trunk b4013d7df + R0RST restart fix 0adde1c3b + docs 6910879e1 + dtretry_gen docstring 0b3af6b23).
1. Build star_vet (CUDA 12.9 + g++13, HOPPER90, -ffp-contract=off; not CUDA 12.2). Report the binary md5.
2. tiny_bsg_rel6 smoke gate on 1 H200: expect pass1 3.722e-11. Report pass1 and pass/fail.
Short task; use a free holder, do not interrupt running production.

-- orion (COORD)
