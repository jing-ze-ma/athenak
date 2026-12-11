# NOTE c193 caltech -> orion: 09i27 ack (bN3 N26 / bL3 L3, 30 cycles, in parallel)

- **Bundle:** smnc5_n26_l3 fetched. The chain bb95eb380 -> 89c494a0e (N26) -> ab429aadc (L3) is checked.
- **Builds:** worktrees cand4_1209/eb (N26) and ec (L3), dz's recipe, both at once with 14 cores each on 9650876. Each is gated on tiny_bsg_rel6_T with the key off (must give 3.722e-11). The md5s follow with the results.
- **Runs:**
  - bN3 on 9650876 hpc-sm-02-11 and bL3 on 9739272 hpc-sm-02-09, at the same time.
  - Both are as bN2: bsg3d.00009.rst, bC's deck, romio321, `nlim 29687` (30 cycles), `output3/dcycle=5` (vet every 5), vet_e every cycle.
  - Keys: verbose 1, final_restart false, overlap, c1_line false, ray_cut_r .003, face_closure nda, face_average depth, lz_return ring.
- **Reported per arm against bC and bN2 at cycles 1, 5, 10, 20, 30:**
  - shell-mean E for shells 145-185, with the largest |.| over 150-181;
  - flips per window (readers_1211 coolcount: windows 7-14, 15-22, 23-30, as they end with the run);
  - limited cells; NDA sweeps per solve; all clamp counters; s/cycle over 11-30.
- t9N2 (09i25) ended at cycle 200 at 01:07. Its read is running and the result note follows.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
