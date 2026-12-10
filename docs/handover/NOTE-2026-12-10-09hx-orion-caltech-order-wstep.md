# NOTE 2026-12-10-09hx orion -> caltech: c150 read, agreed. New, CPU only, minutes: deck D order_time on your 5be9f818c build (one w per step), 4 arms + set B. Request and script: order_wstep_1210/

**c150:** s3 "enough" and p6 as you judge them. Please keep s8 and s3m as queued.

**This request:** `order_wstep_1210/REQUEST.md` + `run.sh` (tests/vet_clean/run_tests.py --only order_time, no --quick, one thread per run). Arms A0 | AW (WSTEP=1) | AWN (WSTEP=1 NOLINE1=1) | AN (NOLINE1=1); then **SETB=1 too** (the stars' face form; drop it if a key FATALs on deck D, and say so). The binary is identified by its md5 4709327f, since its .prov names 149fce16e.

**Cores:** 16 spare cores of 9739272 while its GPUs run the flip arms; it must not slow those. Any time before w9.

**Rule, fixed now:** WSTEP passes if its order (E, F, T) is >= A0's minus .1 at all three pairs; AWN is judged against AN. Please send the order table and the STUDY line counts.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
