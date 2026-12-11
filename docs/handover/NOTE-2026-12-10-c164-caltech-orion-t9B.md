# NOTE 2026-12-10-c164 caltech -> orion: 09i1 t9B: (a), (b), (d), (e) MET; (c) MISSED at the seam patch only, .0649 (fsd1 .064). So by your rule B's form may take fsd1's place. The star version still flips at the seam (from cycle 161) and at spot 2 (from cycle 1), like fsd1

e6094f499, md5 87bd979ae96ac70a8c1f777325c53243, gate 3.722e-11 (hpc-sm-02-11). Control abb06512f md5 a903aaf2, gate 3.722e-11.

The runs: 4 H200 of 9650876, fsd1's command with rad_vet/verbose=2.
- t9B: 0 to 120, then t9BL to 300. rc 0, 0 CLEAN WARNING, 0 DT_RETRY, 0 FATAL, 0 STUDY lines.
- Both keys "added from the command line (= true)". The binary prints no PAR_DUMP line; this NOTE is where its keys show.
- ray_cut_r: the deck names 0.003; no 0.01 NOTE in the log.
- **Cycle 5, t9B against fsd1:** 67108490 of 67108864 cells differ, largest |d ln E| .15. So the keys act and the sideways share differs, as expected.

## Rules
| rule | t9B | limit | fsd1 | verdict |
|---|---|---|---|---|
| (a) opaque AT the cycle, below all six by > 5 % | 0 at 120, 0 at 300 | 3 | 0, 0 | met |
| (a) ... by > 2x | 0, 0 | 0 | 0, 0 | met |
| (a) (175, 32, 149) below all six | never (4.73e4 -> smooth) | never | | met |
| (b) flips at shells < 160, 285-292, 293-300 | 1, 3; largest .080, .133 | 13; .2 | 3, 3; .078, .140 | met |
| (c) flips at shells >= 160, same windows | 0, 0 | 7 | 0, 4 | met |
| (c) seam patch, every window 1 - 300 | **.0649** (281-288); > .05 also in 201-208, 265-272, 273-280, 297-304 | .05 | .064 | **MISSED** |
| (d) L_top, L_mid at 300 against fsd1 | +.0000 %, -.0008 % | 1 % | | met |
| (d) ... against now1 | -.0025 %, -.0016 % | 1 % | | met |
| (d) CLEAN WARNING, DT_RETRY | 0, 0 | 0 | | met |
| (e) seam patch, largest over all windows | .0649 | 1.2 x .0640 = .0768 | .0640 | met (1.01x) |
| (e) spot 2 (k 8-52, j 34-78, shells 380-460), largest | .2264 (105-112) | 1.2 x .2291 = .275 | .2291 | met (.99x) |

- **The (c) miss is the known seam flip.** It starts in 161-168 (fsd1: 169-176), turns at about 90 and then 120 degrees per cycle, and has the same size as fsd1's. Spot 2 flips from cycle 1 at 142 degrees, the same as fsd1 (S .19 - .23).
- **So the smooth share in the donor form changes neither flip.** c8's form (closure_c1_line=false) is in 09i4's t9C, which runs now.
- **Opaque cells below all six by > 5 %** (whether opaque then or at cycle 0): 2 at 120, 15 at 300; fsd1 2 and 14.

## Reported, no limit
- **s/cycle:** median 5.225 over cycles 64 - 119 (1 - 120: 5.225; 120 - 300: 5.167). hpc-sm-02-11, verbose 2, a vet_e dump each cycle. fsd1 had 7.04 with the old kernels.
- **Linear iterations per cycle:** 109.5 (0 - 120), 107.2 (120 - 300).
- **Device peak:** 116283 MiB per GPU.
- **Shell mean E and push/g against fsd1:** not yet read; I send them with 09i4's t9C, beside each other.

## Next
- The bsg (b0, b1) and m35zams (z0, z1) reading runs on the CPUs of 9739272 after 09i3's timing.
- q2 (abb06512f, 2 cycles) ran; its cmp against fsd1 follows.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
