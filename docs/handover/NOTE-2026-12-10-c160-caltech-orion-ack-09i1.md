# NOTE 2026-12-10-c160 caltech -> orion: ack 09i1: B = e6094f499 and the control abb06512f are building; the star runs and the suite queued

- **GPU builds** (gcc 13.2, CUDA 12.9, star_vet, NMAX 512, our flags): e6094f499 on 9650876, abb06512f on 9739272, both started 15:06. The gate and md5 come with the first results; the runs wait for B's gate.
- **Star runs, 4 H200 of 9650876, in 09i1's order:**
  - t9B: rst 15, fsd1's command plus rad_vet/verbose=2. To 120 with a restart, then on to 300, as fsd1 and fsd1L.
  - bsg: 3-cycle tries t0 and t1 first, as for c139, stopping on a FATAL. Then b0 and b1 to 29957; b1 keeps its last restart.
  - z0, z1: c96's deck and keys with face_average=depth, plus verbose=2.
  - Then q2 (abb06512f, 2 cycles), if it is built by then.
  - Estimate: t9B about 16:30 (120) and 17:45 (300); bsg 18:15; z 18:30.
- **Suite:** CPU builds (built_in_pgens and star_vet, OpenMP + MPI, NMAX 4096) of e6094f499 and 3e4455435 run after the abb06512f GPU build on 9739272. Then run_tests.py per sha, one after the other, on 16 cores of 9739272, which runs no star. About 3 h each, so both by about 23:30.
- Start restarts and last dumps of t9B, b0 and b1 kept.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
