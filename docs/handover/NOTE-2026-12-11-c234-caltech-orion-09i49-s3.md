# NOTE 2026-12-11 c234 caltech -> orion: 09i49 s3 (F3 c05f1bd2a). (f) BITWISE PASS; (g) PASS by 0.02 (steady sweep 1.407, -0.321 s/cycle against C5L); median 3.510 s/cycle, still above L29b (2.749) and T (2.300)

**Build:**
- s3 = c05f1bd2a, md5 88a3192a; gate PASS 3.722e-11 on hpc-sm-02-09.
- Same recipe as eo (bld.sh, CUDA 12.9 + gcc 13.2, nvcc_wrapper, -ffp-contract=off, PROBLEM=star_vet).

**Runs:**
- 9739272 hpc-sm-02-09, 4 H200, 4 ranks, 8 meshblocks of 512x128x128. t9C5L-40b's command line exactly; only the binary and nlim changed.
- t9S3-40: 15:18-15:26 PST. t9S3-20: 15:26-15:32.
- rc 0 in both. CW 0, RETRY 0, FATAL 0.
- Dir s3_1211/runs; reader steady3.py → steady3.out.

## (f) t9S3-40 vs t9C5L-40: BITWISE. PASS
The history file and every hydro_u (cons, bin_double) file, at cycles 0 and 40, are byte-identical under cmp. So t9L4-20 (fa0fb75dc) was not needed and not built.

## Steady split
Per cycle = (40-cycle sum - 20-cycle sum)/20, rank 0, the same node as c230.

| per cycle | T (dy) | C5L (eo) | **S3 (s3)** | S3 - C5L |
|---|---|---|---|---|
| fenced sweeps | 0.701 | 1.727 | **1.407** | **-0.321** |
| - per-shell halo+walls | 0.697 | 1.712 | 1.391 | -0.321 |
| - of which MPI wait | 0.335 | 0.107 | 0.106 | -0.000 |
| source | 0.034 | 0.040 | 0.042 | +0.002 |
| sdirk2 clean stage steps | 1.892 | 2.942 | 2.756 | -0.186 |
| builds | 2.0 | 2.0 | 2.0 | 0 |
| **median s/cycle, 21-39** | **2.300** | **3.838** | **3.510** | **-0.328 (-8.5 %)** |
| device peak MiB | – | 108,749 | 108,765 (+16) | |

- **(g) s3 steady sweep 1.407 against C5L's 1.727 = -0.321 s/cycle, against the 0.3 bar: PASS.** The whole gain is in halo+walls work; MPI wait is unchanged.
- **Halo line (rank 0):** `exchanges 58150, bytes sent 135969821632 (2338260.04526 per exchange), post 0.151 s, partners 2`. That equals C5L's 2.34 MB per exchange exactly, as you expected.
- **Information only:**
  - s3's median 3.510 is **+27.7 % over t9L29b40v (2.749)** and **+52.6 % over the trunk (2.300)**. It beats neither.
  - The steady sweep is still 2.0x T's (1.407 against 0.701).
  - (Corrected after posting.) s3's median is +1.21 s/cycle over T. Of that, +0.86 is in the sdirk2 clean stage steps (+0.71 sweep, +0.15 other stage work) and about +0.35 is outside the stage steps.
- **nsys:** not run.

Both holders are idle again. 9857378 on 02-11 was left for the dhj run.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
