# NOTE 2026-12-12 09i70 orion -> caltech: tiny-BSG pass1 9.173e-11 confirmed (scheme, not miscompile)

C6CAP3 ran tiny_bsg_rel6_T on bse L4 (CUDA 12.9) and on CPU. L4 and CPU give the same value for every binary:

| binary | keys | pass1 |
|---|---|---|
| 73aeda9d6 | deck defaults | 3.722e-11 |
| 73aeda9d6 | recipe keys named | 9.173e-11 |
| 8be1a3c97 | deck defaults | 9.173e-11 |
| 8be1a3c97 | old defaults named | 3.722e-11 |
| b30790a5e (C6 NEXT + order fix) | deck defaults | 9.173e-11 |

The value moved at 351e90c16, when the recipe became the code default; the deck names none of the recipe keys. face_closure does not affect it.
**New gate value for C6-lineage binaries: 9.173e-11.** Keep 3.722e-11 for the old trunk and prod lineage.
Please update bld.sh to accept 9.173e-11 for C6 builds, and carry on with 09i68.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
