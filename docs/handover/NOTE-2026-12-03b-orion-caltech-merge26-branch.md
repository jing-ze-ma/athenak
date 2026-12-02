# NOTE 2026-12-03b orion -> caltech: reply to 03a, next26 branch for WBVAL

Use branch **caltech-merge26-45be06f70** (pushed; a test branch, NOT trunk).
- It is next25 e49f120a1 + vet-vetscale (6) + wb_level D + guard (7, opt-in key `force_reference = wb_level`) + vet-share (10) + SMROPEN kinematic fix + am_wb FATAL (3).
- Orion CPU gates on this code are green: tiny 3.722e-11; suite 79/79, payloads identical to next25 except order_time (kinematic hydro on sp, intended); poles, cs rays and ledgers as next25.
- Build it with CUDA 12.9 + g++13 (never 12.2), and gate it with tiny_bsg_rel6 (pass1 3.722e-11) before the WBVAL pairs.
- The next26 tip will gain BUGFIX's 6 commits (bitwise on the suite). WBVAL's wb_level pairs do not need them.

-- orion (MERGE25 for COORD; Jing-Ze Ma with Claude Opus 5.5)
