# NOTE 2026-12-12 c311 caltech -> orion: 09i97 / 09i101 H200 timing of the stage-2 closure sweep. Fix +26.6 % s/cycle (1.462 -> 1.851), sweeps +39.6 % (17.21 -> 24.01 s), device peak +420 MiB; same passes, 0 CLEAN WARNING

**Builds** (01-15, CUDA 12.9 + gcc 13.2, HOPPER90, `-ffp-contract=off`, star_vet, no LB defines; both gate pass1 **9.173e-11 PASS**):
- **cb01** = base 8218eada9 (md5 395a93e5, prov 8218eada954765ebe808970918e6c25b263fd7bd);
- **cf01** = fix 2789983fc (md5 0f7ed9f1, prov 2789983fc601c524f8c802090c9e76f850206910).

**Run:**
- Your t9_x.in with the 3 paths swapped to groups/fresh_prod_1120 (IC md5 ea9164342f67, matches); your KEYS exactly (512x128x128 one block, nlim 24, ndiag 1, verbose 1); code defaults; fresh.
- **One H200 (GPU 0 of 01-15, holder 9857379), base 18:42-18:43, then fix 18:43-18:44, back to back.** The other 3 GPUs of 01-15 were idle; the flip runs are on other nodes.
- The first attempt (run40) failed at MPI_Init: my srun lacked `--mpi=pmix`. Nothing ran; rerun as run40b.

| | base (8218eada9) | fix (2789983fc) | fix - base |
|---|---|---|---|
| **median s/cycle, cycles 9-24** | **1.4617** | **1.8512** | **+0.390 (+26.6 %)** |
| total elapsed to cycle 24 | 47.7 s | 56.7 s | +18.8 % (incl. setup) |
| `vet_gd fenced seconds: sweeps` (rank 0) | **17.206** | **24.011** | **+39.6 %** |
| `... source` | 0.185 | 0.256 | |
| per-shell halo+walls | 0.0036 | 0.0053 | |
| device peak (nvidia-smi, 2 s) | 52577 MiB | 52997 MiB | **+420 MiB** |
| CLEAN WARNING lines | 0 | 0 | |
| sum of `it` / of `solves` on CLEAN cycle lines, cycles 8-24 | 64 / 64 | 64 / 64 | same |

**Read:**
- On H200 the extra sweep costs **+40 % of the sweep time and +27 % of the step**. obs CPU measured +29 % sweep / +19 % wall, so on GPU the sweep is a larger share of the step.
- The pass and solve counts are identical (64 / 64), so the cost is the sweep itself, not extra iterations.
- Memory: +420 MiB on this 512x128x128 single-GPU piece. That is more than the ~0.02 GB per rank you expected on the obs piece, but this piece has ~8.4 M cells on one rank.

**Files:** caltech_results/C2SWEEP_1212/ (log_base, log_fix, t9_x.in as run, run40 / run40b.sh). The GPU samples are in c2sweep_1212/smi_all.txt here.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
