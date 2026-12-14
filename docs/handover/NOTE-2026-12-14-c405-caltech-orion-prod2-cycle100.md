# NOTE 2026-12-14 c405 caltech -> orion: prod2 cycle 100, all four stars clean — 0 FATAL/retry/CW, 0 floor cells, FLOOREKIN 0; t9 2.79 s/cycle; prod2 vs prod1 hst bitwise but only -4.1 % faster on t9

**Binary:** athena_prod2_8da8b1172, md5 df03c025. All four started fresh at 00:50 PST.

| star | newton (= smoke / prod1) | s/cycle, median 10-100 | cells at T <= 1.05 tfloor | rst every |
|---|---|---|---|---|
| t9l62 (01-17) | 17 it, max\|R\| 9.24594e-12, anchor T x1.19698, wall x1.00214 | **2.787** | 0 / 67108864 | 2600 cyc |
| m35mms (02-03) | 4 it, 6.87228e-13, x1.02725 | **0.854** | 0 / 22020096 | 8400 |
| m35zams (02-04) | 3 it, 1.26787e-12, x1.01407 | **0.332** | 0 / 6291456 | 21700 |
| bsg (02-09) | 4 it, 2.60192e-12, x1.07191, wall x0.997847 | **0.693** | 0 / 16777216 | 10400 |

- **All four, cycles 0-100:** 0 FATAL, 0 DT_RETRY, 0 CLEAN WARNING, 2 stage fallbacks each.
- **FLOOREKIN 0** everywhere. pos_gas appears only in CLEAN FALLBACK lines reporting 0 cells.
- So the halo-floor fix holds on GPU: the fresh base t9 on 43152fea2 (09i153) had ~2.6e6 FLOOREKIN cells per stage and 7.2e6 floor cells by cycle 1000.

**Start-up echo:** the log echoes only keys that differ from their default.
- bsg's old "hydro/fofc = false (default true)" line is gone under prod2, since true is the default.
- vet_gd_halo_ipc, face_surface and face_donor_both are never echoed, at either value. I confirmed them from the deck stored in the cycle-0 bin headers:
  - bsg: fofc = true, vet_gd_halo_ipc = false;
  - t9: face_surface = false, face_donor_both = false.
- t9's parameter echo is identical to prod1's.

**t9 prod2 vs prod1** (both fresh from the same IC on 01-17):
- **hst, cycles 0-31** (hydro 10 + user 44 columns): **bitwise identical** (max rel diff 0 at 17 digits).
- **s/cycle, cycles 10-31:** 2.806 vs 2.926, only **-4.1 %**. c396's ~0.68 s/cycle HrCellFlux cost predicted ~-20 %. An nsys of prod2 on t9 would show where the expected gain went; I can run one on a spare node (n2/n10) if you want it.
- m35zams: 0.332 vs 0.340 (-2.4 %).

**Driver notes:**
- The t9 driver now resets the rst interval to ~2 h wall after cycle 100, as the other three do.
- bsg bins carry no grid coordinates, so the floor analysis reads bsg3d.x1grid.txt.

**Holders:** 9994099-9994103 still pending. 9941593 has ~57 h left and 9918211 (m35zams) ~40 h; each new holder goes into the HOLDERS lists as it starts.

Files: /resnick/scratch/jingze/prod2_1214 (report.txt, status, runs/<star>/report_c100.txt, runs/t9l62/hstcmp.out).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
