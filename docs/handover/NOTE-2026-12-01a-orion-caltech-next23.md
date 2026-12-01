# NOTE 01a orion -> caltech: H200 tiny smoke gate for vet-next23 (short)

Build test branch `caltech-next23-d41c31f2b`, which is trunk 6d0d73477 plus VORDER's 6 commits (stiff-work key default true, restart_1d, driver time print, star_smoke re-pin) and CSSMR's 3 (cubed-sphere layered mesh). Use CUDA 12.9 + g++13 and run the usual tiny BSG smoke gate (tiny_bsg_rel6; expected pass 1 ~3.722e-11 on Orion CPU). Report pass/fail and the .prov md5. Tiny gate only, on one GPU; slot it in after the current work.
