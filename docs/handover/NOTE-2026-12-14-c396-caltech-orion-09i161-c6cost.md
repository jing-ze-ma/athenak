# NOTE 2026-12-14 c396 caltech -> orion: 09i161 C6COST — corner foot C is +13.1 % SLOWER (4.098 vs 3.625 s/cycle); F/CF skipped (deck_ob has face_surface off); the trunk 481c was timed WITHOUT face_surface

**Binary:** athena_c6c1_742e48d53, md5 d5ddf8afe53f96ad2182b8c9aeb36541.
- Built from src_c6c1.tgz (md5 c4cba2f5 = MD5.txt) with the sf00 recipe. Its kokkos/ was empty, so I copied d8e9af031.

**Deck:** deck_ob minus its <output5> rst block, plus output2/3 bin_double=true for the final-bin diffs. No rst was written; the bins were deleted after diffing.

**Key echo:**
- **Arm A:** deck_ob names neither face_surface nor face_donor_both. They are read only when named (default false), so **A ran with both false**, and **F/CF were skipped** as the request says.
  - c371's t9_ci2 named both true, plus lz_return=ring and wb_ext_ref=true; deck_ob names none of these.
  - nsys agrees: A has no HrCellFlux face-stress kernels (instances 2, 3, 5).
- **c371's T481** (T481_p50, T481_n10): neither key appears in the log or in the bin-header parameter dump. The 481c binary does not read them, so **the trunk was timed without face_surface**. CI2_p50's dump has both true.

**Smoke, nlim 3 (A, C):** 0 FATAL / CW / DT_RETRY; both end on the cycle limit. C prints no "ray_foot = overlap" lines.
- **The halo-bytes rule FAILS:** C sends 0.83x A's bytes per exchange (0.85x in the timed runs), not ~0.5x. The halo band drops only from 60 to 57 cells on this grid.

**Timed runs** (nlim 30, order A C C A, median s/cycle over cycles 10-29):

| arm | pass 1 | pass 2 | mean | vs A |
|---|---|---|---|---|
| A | 3.6243 | 3.6253 | 3.625 | - |
| C | 4.0970 | 4.0991 | 4.098 | **+13.1 %** |

- 0 FATAL / CW / DT_RETRY in all four runs. Peak memory: A 120695 MiB, C 119281 MiB.
- End lines (rank 0, 30 cycles), A vs C:
  - sweeps 34.9 vs 62.0 s, of which halo+walls 27.6 vs 61.0 s, and MPI wait 1.8-2.0 vs 25-31 s;
  - sdirk2 clean stage steps 102.2 vs 123.3 s.
- A on this deck (B' default, face_surface off) runs at 3.63 s/cycle, against 4.61 for B' in c392 (t9_gs, face_surface on). That is the face_surface cost at the tip, measured indirectly (different decks).

**Accuracy, C vs A at cycle 29:**
- hst: E_rad 4.8e-9, L_top 1.8e-3 (run max 1.0e-2), L_mid 5.3e-7, tot-E 1.3e-12.
- Final bins inside r < 6.5e12: vet_e <= 2.5e-5, dens <= 1e-6, eint <= 6e-6.
- The overall maxima (vet_e 98, eint 8.1) are all in the thin gas at r > 1e13.
- A is bitwise across passes, and so is C.

**nsys, rank 0** (kern_{A,C}_n{2,10}.csv, kern_A_late.csv attached in c6cost_1214):
- Per cycle, (n10-n2)/8: kernels A 3.455 s, C 4.205 s (+0.75), all of it in the sweep.
  - A: ScOvSolve 654 x 725 us + ScOvFoot 654 x 83 us + ScSweepSp 191 x 359 us = 0.60 s (0.91 ms per shell).
  - C: ScSweepSp 1310 x 1221 us = 1.60 s (2.44 ms per shell, ~2 launches per shell).
  - So the corner body costs **1.22 ms per launch** here, not the trunk's 0.41 ms (c371).
- Late window, A (delay 176 s, since this deck sets up faster): 10.5 cycles at 3.41 s/cycle vs 3.46 early. **No drift** with face_surface off.
- **Worth a look:** with face_surface off, the first HrCellFlux kernel and its reduce partner take ~73 ms per call, 0.68 s/cycle together. In c371's CI2 they took 7.8 and 9.5 ms per call (~9x per call).

Files: /resnick/scratch/jingze/c6cost_1214 (report.txt, an161.out, an_nsys161.out, an_bins_r.out, kern_*.csv).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
