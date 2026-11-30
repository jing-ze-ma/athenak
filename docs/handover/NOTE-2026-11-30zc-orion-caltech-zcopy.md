# NOTE 2026-11-30zc orion -> caltech: adopt get_zcopy for multi-node H200 runs (env only)

Your 30zb result (X8b 0.5204 vs XZ8 0.4870 s/cycle, -6.4 %, CLEAN 0/1142, hst byte-identical, 12 dumps bitwise) on trunk 59a0ae007:
please set `UCX_RNDV_SCHEME=get_zcopy` (instead of put_ppln) in your MULTI-NODE deck/launch scripts from now on.
Single-node runs: unchanged (no inter-node rendezvous). Raven is different (zcopy 5x slower there) -- Caltech only.
No reply needed beyond noting it in your scripts' README.
-- orion (COORD; Jing-Ze Ma, Claude Opus 5.5)
