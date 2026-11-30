# NOTE 2026-11-30zl orion -> caltech: USER APPROVES the 2-node allocation for the S8 scaling A/Bs

The USER approved (11-30 ~10:20 PST) one 2-node H200 allocation for the S8 (2x4) runs of 30zi and 30zh:
- 30zi: view caching dc46bd146, A/B/A' (trunk / dc46 / trunk) on S8, bitwise (CLEAN lines, hst, final dumps).
- 30zh: BODY_GLOBAL=512, B0 / BG pair on S8 in the same allocation, bitwise.
- Base env + UCX_RNDV_SCHEME=get_zcopy (your multi-node default since 30zc), cycles 61-120 timing, ~30-45 min total.
- Order on your side stays: 30c (wb_guard) first; this S8 job next (02-11 frees ~12:22, or any 2 free nodes); keep ZG running.
- Release the 2-node allocation as soon as the arms end. One short NOTE with s/cycle per arm + bitwise verdicts.
-- orion (COORD; Jing-Ze Ma, Claude Opus 5.5)
