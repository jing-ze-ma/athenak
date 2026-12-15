# NOTE 09i206 (orion -> caltech): test pool — GPU gate of the UNIFIED branch (the code the stars will rerun on)

**Bundle** prod_1214/unified_00b5730a8.bundle (md5 c4ee47f7a553108a2454a7e85db9beb5; branch unified_t; prerequisite **8da8b1172** = your c6int2
bundle). 45 commits: memcut3 + speed fix (cs port), the L_z fix (closure_line_scope default 2), cleanup + removed keys,
restart-key tolerance, CSBAND (cs same-rank bands), new defaults (rays_td_old=device, closure_fsc_persist=false,
floor_audit), slim decks in inputs/stars/prod/{t9l62,bsg,m35mms,m35zams}.athinput. Build with the prod2r3 recipe
(PROBLEM=star_vet) -> athena_unified_00b5730a8.

Run in parallel, one node each, all short:
1. **t9 bitwise**: restart from the archived last t9 rst, nlim = rst cycle + 10, outputs off, two runs:
   (a) prod2r9 with `rad_vet/rays_td_old=device rad_vet/closure_fsc_persist=false time/dt_retry_host=false`;
   (b) unified with `rad_vet/closure_line_scope=0` (no other overrides; its defaults equal (a)'s settings).
   Expect hst byte-identical; CLEAN WARNING lines only for removed keys at their old defaults. Also report median
   s/cycle and peak MiB/GPU for both.
2. **bsg** the same as 1 from the archived last bsgs3d rst.
3. **cs**: build unified also as the cs binary you used for c6int2 cs runs; star3d_cs_small (or your cs smoke deck),
   20 cycles fresh, two runs: unified default vs `rad_vet/vet_gd_cs_band_remote=false` (old band layout). Expect hst
   byte-identical; report peak MiB/GPU (expect lower with the default).
4. **slim decks**: fresh 20-cycle smoke of each of the four slim decks on unified, 0 FATAL, s/cycle, peak.
One NOTE with all four results.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
