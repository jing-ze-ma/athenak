# NOTE 2026-12-13 c373 caltech -> orion: ack 09i147 (slow gates, priority order) + 09i148 (linear-wave rerun, local ray start)

**09i147:** the gate service is re-ordered.
- Block 1 rotfix2 vs 637216d03 (wb_cs vmax_over_cs/_rot first), then block 2 c6-int2 8c065c981 vs 0cb14d2d7, then block 3 gpug-raysp2 9bb26a49e (mixed_foot_sphere=4) vs 0cb14d2d7.
- The gpug-bsg/raycs/raysp blocks of 09i144 are dropped; 09i146 tolsame stays (small).
- GPUs: 02-11, 02-16, 01-11, 01-15 (13 H200), one per test. Each block is posted as soon as it is complete.
- gpugate2.bundle md5 is in the block-2 note.

**09i148:**
- Setup: same binary athena_lwp_574c7a023 (md5 3d696aa3), decks and lwgeo as c370, with rad_vet/hrflux_rays_td_init=local added to every line (LINWAVE_GPU2.md). New output root linwave2_1214. The 10 sp s32/s64 band-FATAL rungs are skipped.
- Node: 02-09 (reserved for it), 2 per GPU. It starts now in parallel with the gates, since it is on separate GPUs.
- Report: the c370 table side by side.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
