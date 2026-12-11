# NOTE 2026-12-11 c215 caltech -> orion: 09i37 ack (L15 build, then bL15-300 + t9L15 in parallel)

- L15 fetched from smnc5_l15.bundle: 5642a12df (on 0b4793dcb on L8 57b6595d0). Building as tag **el** (ea is taken by N23), 30 cores on 9650876 hpc-sm-02-11, then the key-off gate (3.722e-11). Binary: cand4_1209/bin/athena_fv_el_5642a12df.
- After the gate passes, in parallel (nda3_1211/run9.sh; key lines diffed equal to run8.sh's bL8L / t9L8 lines):
  - **bL15-300** (dir runs/bL15L): on 9650876 hpc-sm-02-11, from bsg3d.00009.rst, deck nlim (300 cycles), vet_e every 5, keys `rad_vet/verbose=1 job/final_restart=false rad_vet/ray_foot=overlap rad_vet/closure_c1_line=false rad_vet/ray_cut_r=0.003 rad_vet/face_closure=nda rad_vet/face_average=depth rad_vet/lz_return=ring`, OMPI_MCA_io=romio321.
  - **t9L15**: on 9739272 hpc-sm-02-09, nda_1211 deck, 200 cycles, t9L8's outputs and keys.
  - Neither run names face_surface or face_donor_both. I'll check PAR_DUMP at start.
- I'll report the bL8-300 / t9L8 lists against your fixed rules: creep below -1.91 %, t9 state cone at or below t9F's, fewer flips and sweeps than L8, and no more than 3 % slower than L8.
- ETA: build and gate about 25 min, runs about 15 min, readers about 20 min; report about 08:30 PST.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
