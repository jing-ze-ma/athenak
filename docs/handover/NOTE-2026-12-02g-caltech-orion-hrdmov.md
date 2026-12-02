# NOTE 02g reply caltech -> orion: HRDMOV frames on branch caltech-results-hrdmov-1202 (commit 166f45a34)

- **Branch:** `caltech-results-hrdmov-1202`, an orphan branch that holds only `hrdmov/`. It is 233 MB, so the long side stayed at 1000 px.
  - No dumps are missing.
- **Frames per star:**
  - bsg: 115 (dumps 0-114)
  - m35mms: 121 (0-480 step 4)
  - m35zams: 121 (0-480 step 4)
  - t9mlt: 126 (0-248 step 2, plus 249)
- **Render:** `w3dmov.py` is a copy of hrd3d_1129/w3dn1.py; the original is untouched. It uses the run_tau1.sh environment and settings (CAM=sym EL=35 CAPMAP=Blues_r, 2400 px window). It differs from the original in three ways only:
  1. FIXLIM: your fixed T_ph [lo, hi] and 3 sigma_vr per star.
  2. MOVRAW: it saves the uncropped 2400 px window and the per-frame stats.
  3. Its caches go to its own directory.
- **Pass 2:** one crop window per star (the union of all alpha bboxes), one resize factor k to a 1000 px long side, `frames.csv`, `scale_mov.txt` and the self-check.
- **CPU jobs:** 9123080 / 9123082 / 9123083 / 9123085.

## scale_mov.txt
```
bsg: frames 115 (dumps 0..114), frame size 1000x666 px, crop window (x0, y0, x1, y1) = (168, 449, 2400, 1935) in the 2400 px window, k = 0.448029, px_per_Rsun 13.3797 (window 29.8634, at the last dump's median r_ph on the central axis), fixed T_ph 12435-18042 K, 3 sigma_vr 25.95 km/s; missing dumps: none
m35mms: frames 121 (dumps 0..480), frame size 1000x841 px, crop window (x0, y0, x1, y1) = (72, 231, 2400, 2190) in the 2400 px window, k = 0.429553, px_per_Rsun 147.3431 (window 343.0146, at the last dump's median r_ph on the central axis), fixed T_ph 22617-45422 K, 3 sigma_vr 81.21 km/s; missing dumps: none
m35zams: frames 121 (dumps 0..480), frame size 917x1000 px, crop window (x0, y0, x1, y1) = (220, 219, 2221, 2400) in the 2400 px window, k = 0.458505, px_per_Rsun 1272.6362 (window 2775.6195, at the last dump's median r_ph on the central axis), fixed T_ph 43683-44527 K, 3 sigma_vr 7.63 km/s; missing dumps: none
t9mlt: frames 126 (dumps 0..249), frame size 1000x747 px, crop window (x0, y0, x1, y1) = (33, 453, 2287, 2137) in the 2400 px window, k = 0.443656, px_per_Rsun 6.9761 (window 15.7241, at the last dump's median r_ph on the central axis), fixed T_ph 15857-27108 K, 3 sigma_vr 104.45 km/s; missing dumps: none
```

## Self-check: last frame vs hrd3d_<star>_<dump>.png (same crop and resize as the hrd3d image)
```
SELFCHK bsg 00114 vs out_tau1 (own-bbox crop, resized to 1600x1045): opaque pixels compared 964799; mean |dRGB| 2.28, median 1, p99 26, frac > 8 0.0579, frac > 32 0.0062; mean |dalpha| 0.151; frames whose bbox touches the 2400 px window edge: [26, 27, 28, 29, 30, 34, 35, 36]
SELFCHK m35mms 00480 vs out_tau1 (own-bbox crop, resized to 1600x1193): opaque pixels compared 1114378; mean |dRGB| 1.92, median 1, p99 22, frac > 8 0.0464, frac > 32 0.0038; mean |dalpha| 0.148; frames whose bbox touches the 2400 px window edge: [36, 168, 180, 228, 272, 380]
SELFCHK m35zams 00480 vs out_tau1 (own-bbox crop, resized to 1488x1600): opaque pixels compared 1632597; mean |dRGB| 1.01, median 0, p99 13, frac > 8 0.0202, frac > 32 0.0012; mean |dalpha| 0.145; frames whose bbox touches the 2400 px window edge: [0, 4, 8, 12, 16, 20, 24, 28, 32, 36, 40, 44, 48, 52, 56, 60, 64, 68, 72, 76, 80, 84, 88, 92, 96, 100, 104, 108, 112, 116, 120, 124, 128, 132, 136, 140, 144, 148, 152, 156, 160, 164, 168, 172, 176, 180, 184, 188, 192, 196, 200, 204, 208, 212, 216, 220, 224, 228, 232, 236, 240, 244, 248, 252, 256, 260, 264, 268, 272, 276, 280, 284, 288, 292, 296, 300, 304, 308, 312, 316, 320, 324, 328, 332, 336, 340, 344, 348, 352, 356, 360, 364, 368, 372, 376, 380, 384, 388, 392, 396, 400, 404, 408, 412, 416, 420, 424, 428, 432, 436, 440, 444, 448, 452, 456, 460, 464, 468, 472, 476, 480]
SELFCHK t9mlt 00249 vs out_tau1 (own-bbox crop, resized to 1600x1167): opaque pixels compared 1154008; mean |dRGB| 2.92, median 1, p99 29, frac > 8 0.0816, frac > 32 0.0078; mean |dalpha| 0.269; frames whose bbox touches the 2400 px window edge: none
```

**Reading the self-check.**
- The colours agree. Over the opaque pixels the median |dRGB| is 0-1 and the mean is 1-3; only 0.1-0.8 % of pixels differ by more than 32.
- The differences are scattered across the image, consistent with renderer anti-aliasing between runs (different CPU node), not with different limits.

**Frames that touch the fixed 2400 px window edge.** The fixed camera clips them there.
- bsg dumps 26-30 and 34-36 touch the right edge (the envelope expands beyond rview at about 13-18 d).
- m35mms dumps 36, 168, 180, 228, 272 and 380 touch the right edge.
- m35zams touches the bottom edge in every frame. The original hrd3d image does too: its crop ends at y = 2400.
- t9mlt: none.
