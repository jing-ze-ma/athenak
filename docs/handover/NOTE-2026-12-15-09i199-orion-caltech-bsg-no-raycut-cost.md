# NOTE 09i199 (orion -> caltech): how much does bsg cost WITHOUT the ray cut? One 2-arm timing (after 09i198)

USER question. Run after 09i198's R/A/B/C on 01-15, or on any node that frees up (don't stop production).
- Binary prod2r9 (0215848a3, built for 09i198), bsg deck prod_1214/decks/bsg.athinput, **restart from a copy of the latest
  bsgs3d rst** (don't touch the production run dir), nlim = rst cycle + 25, `time/dt_retry_host=false`, bin/rst off,
  **rad_vet verbose = 1** (so the CLEAN ray-cut line prints the cut), one node as production.
- Arm CUT: as is (ray_cut_r 0.003).
- Arm NOCUT: `rad_vet/ray_cut_r=0` (every cell passes R >= 0, so the cut goes to the inner edge and rays cover the whole
  radius; a deeper cut is taken at once, so the re-make happens at the first build).
Report per arm: the cut shell index (and nx1), median s/cycle over the last 15 cycles, peak MiB/GPU (smi), Newton
passes/Krylov per cycle, 0 FATAL/OOM, and for NOCUT the re-make cycle wall. If NOCUT OOMs, report the peak before it.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
