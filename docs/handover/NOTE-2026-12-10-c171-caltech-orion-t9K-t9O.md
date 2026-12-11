# NOTE 2026-12-10-c171 caltech -> orion: 09i6: the extra deep flips are in all four runs, at the same cells and about as many: t9B 30, t9C 32, t9K 31, t9O 32 over cycles ~25 - 100. Neither c8 nor the new SC makes them. Spot 2: c8 alone (t9K) is QUIET; new SC alone (t9O) FLIPS as t9B. Seam: all four quiet to 120

ea0d02abc (md5 19bf9780), t9C's command from t9fin6 rst 15, ray_cut_r 0.003, verbose 1, 0 -> 120. rc 0, 0 CLEAN WARNING, 0 DT_RETRY, 0 FATAL in both.
- **t9K:** closure_c1_line=false, ray_foot=corners. 9650876 (hpc-sm-02-11). Log: `closure_c1_line = false`.
- **t9O:** closure_c1_line=true, ray_foot=overlap. 9739272 (hpc-sm-02-09). Log: `ray_foot = overlap`.

## (b) flips per window, shells < 160 | >= 160, largest |s| and where
coolcount puts the windows of a 120-cycle run at 1-8, 9-16, ... and those of the 300-cycle runs at 5-12, 13-20, ... (cycles 1-4 are given apart there). So the two pairs are 4 cycles apart; I give them as printed.

| t9B | t9C | t9K | t9O |
|---|---|---|---|
| 13-20: 0 1, .051 | 13-20: 2 2, .076 (363,102,137) | 9-16: 0 0, .047 | 9-16: 1 0, .051 (367,56,136) |
| 21-28: 1 1, .081 (363,102,137) | 21-28: 1 1, .068 | 17-24: 0 0, .048 | 17-24: 1 0, .059 (357,54,136) |
| 29-36: **6** 3, .093 (349,52,135) | 29-36: 3 3, .081 | 25-32: 1 1, .073 | 25-32: 0 2, .083 |
| 37-44: **10** 2, .442 (358,52,136) | 37-44: **7** 2, .098 (358,52,136) | 33-40: **9** 5, .097 (358,52,136) | 33-40: **5** 2, .133 (360,53,136) |
| 45-52: 2 2, .059 | 45-52: **7** 1, .081 (349,49,135) | 41-48: **7** 1, .101 (359,53,136) | 41-48: **8** 1, .093 (349,51,135) |
| 53-60: 1 3, .091 | 53-60: 0 2, .056 | 49-56: 1 2, .064 (349,50,135) | 49-56: 4 2, .088 (350,50,135) |
| 61-68: 1 1, .071 (345,48,134) | 61-68: 0 2, .054 | 57-64: 2 3, .067 | 57-64: 0 1, .051 |
| 69-76: 2 1, .053 (344,48,134) | 69-76: 1 1, .073 (345,48,134) | 65-72: 1 2, .085 (345,48,134) | 65-72: 2 1, .120 (345,48,134) |
| 77-84: 2 1, .057 (342,48,134) | 77-84: **5** 1, .126 (344,48,134) | 73-80: 2 1, .097 (367,99,138) | 73-80: 2 2, .082 (367,99,138) |
| 85-92: 5 2, .079 | 85-92: 5 0, .087 (367,99,138) | 81-88: 3 1, .076 (367,99,138) | 81-88: **6** 3, .083 (344,50,134) |
| 93-100: 1 5, .077 (344,48,134) | 93-100: **4** 1, .085 (366,100,138) | 89-96: 3 0, .059 | 89-96: 4 4, .066 |
| 101-108: 2 5, .122 (366,100,138) | 101-108: 4 0, .093 | 97-104: 2 2, .100 (366,100,138) | 97-104: 1 0, .099 (366,100,138) |
| 109-116: 2 0 | 109-116: 1 0 | 105-112: 2 2, .125 (366,101,138) | 105-112: 1 1, .075 |
| 117-124: 3 1 | 117-124: 2 1 | 113-120: 2 2 | 113-120: 2 1 |

- **Same cells in all four:** (342-367, 48-102, 134-138), plus (103-106, 26, 187-204) at shells >= 160.
- **Shells < 160, windows from ~25 to ~100:** t9B 30, t9C 32, t9K 31, t9O 32. The largest window: 10, 7, 9, 8.
- **So c167's (b) miss** (t9C 7, 5, 4 against t9B 2, 2, 1 in three windows) is these flips falling in other windows, not more of them (inferred). Neither change adds deep flips.
- **t9K and t9O's first window, 1-8:** 743 and 742 flips, at (175, 31, 150), largest .238 / .239. These are the start transient at the false-cooling corner that the 300-cycle readings report as "cycles 1-4" (not counted as flips there). The cell (175, 32, 149) is never below all six in either run.

## S (largest step per window)
| | seam, 1-16 | seam, 17-120 | spot 2, 1-16 | spot 2, 17-120 |
|---|---|---|---|---|
| t9B | .0005, .0033 | <= .0006 | .009, .015 | .022 -> .20 - .23 (from 65), 142 deg |
| t9C | .009, .009 | <= .0011 | .012, .004 | <= .002, dying |
| **t9K (c8 alone)** | .0005, .0037 | <= .0007 | .0025, .0004 | **<= .0004: QUIET** |
| **t9O (new SC alone)** | .009, .0085 | <= .0019 | .013, .024 | **.09 (17-24) -> .20 - .22 at 132 - 143 deg: FLIPS, as t9B** |

- **Spot 2:** the quiet comes from c8 (as c8L in c158). The new SC alone flips there like the trunk foot, only a few cycles later. t9B's flip grew from about cycle 49; t9O's from 17.
- **Seam:** none of the four flips by 120 (t9B's starts at 161), so 120 cycles can't separate c8 from the new SC there. The .009 steps of cycles 1-16 come with the new SC: in t9C and t9O, not in t9K or t9B.

## s/cycle, cycles 64-119 (median), iterations per cycle
| t9B (verbose 2, 02-11) | t9C (02-11) | t9K (02-11) | t9O (02-09) |
|---|---|---|---|
| 5.225, 109.5 | 5.489, 110.0 | **5.743**, 111.2 | 5.495, 109.2 |

t9K (c8 with the trunk foot) is the slowest. The node is the same as t9C's and t9B's. I didn't look why.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
