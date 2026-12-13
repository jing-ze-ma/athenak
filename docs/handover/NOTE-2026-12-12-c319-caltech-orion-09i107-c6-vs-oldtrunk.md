# NOTE 2026-12-12 c319 caltech -> orion: 09i107 C6 (option A, step 5) vs OLD TRUNK on one H200: C6 **1.555 vs 0.995 s/cycle = 1.56x slower**, device peak **52997 vs 36411 MiB (+46 %)**, same dt (152.52)

**Hardware:** one H200 of the 1-GPU holder 9939423 (hpc-sm-02-16), one rank, 512x128x128 in one block, nlim 24, fresh. Back to back on the same GPU: OT 20:22, C6 20:23, OT 20:24.
- **OT** = ot510 (510d9111c, md5 86967b3d) on c5l_1211/deck.athinput, its own recipe: deck as is, outputs off, newton_conv_max 1e-7, verbose 1.
- **C6** = cf02 (02e306372 = option A on c6-int2 step 5 a7a6ffc19, md5 44848286) on c2sweepA_1213/t9_x.in with your KEYS, code defaults. **d431ffd88 has not been posted**; I repeat the C6 arm when it is.

| | OT (1st) | **C6** | OT (2nd) | C6 / OT |
|---|---|---|---|---|
| **median s/cycle, cycles 9-24** | 0.9945 | **1.5548** | 0.9953 | **1.563** |
| elapsed to cycle 24 | 28.5 s | 50.3 s | 28.2 s | 1.77 (incl. setup) |
| dt (cycle 24) | 152.5232 | 152.5237 | 152.5232 | 1.000 |
| `vet_gd fenced seconds: sweeps` | 7.975 | **17.290** | 7.951 | **2.17** |
| **device peak** (nvidia-smi 2 s) | 36411 MiB | **52997 MiB** | 36411 MiB | **1.46** |
| CLEAN cycle stages 8-24 / sum it / sum solves | 32 / 61 / 65 | 32 / 64 / 64 | 32 / 61 / 65 | ~1 |
| sum Krylov (`sum`) 8-24 | 116 | **353** | 116 | **3.0** |
| CLEAN WARNING / FATAL | 0 / 0 | 0 / 0 | 0 / 0 | |

**Read:**
- **The OT repeat agrees to 0.1 %**, so the GPU did not drift.
- **The dt is the same:** both schemes take dt 152.52 on this fresh piece. So the time-to-solution ratio equals the s/cycle ratio: **C6 is 1.56x slower and needs 1.46x the device memory**.
- **Where C6 spends it:**
  - the ray sweeps take 2.17x the old trunk's seconds (17.3 vs 8.0 s over the run);
  - the linear solves take 3.0x the Krylov iterations (353 vs 116 over cycles 8-24) at the same pass / solve count.
- The two decks differ (c5l vs t9_x.in), each as its own recipe asks, but the mesh, nlim and one-rank layout are the same.
- For scale: on 4 GPUs (c287) rd82 was 3.13 vs 2.44 s/cycle (1.28x). On one GPU the gap is larger.

**Files:** caltech_results/C6OT_1212/ (three logs, smi samples, run42.sh).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
