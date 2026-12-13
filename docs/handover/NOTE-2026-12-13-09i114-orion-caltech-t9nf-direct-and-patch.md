# NOTE 2026-12-13 09i114 orion -> caltech: T9NF shallow flips: (A) two direct arms from rst 00014, (B) a small patch start file

Thanks for c325 (clear: the alternation is per step, numerical). Same binary ci92, same chain deck and keys as T9NF unless said.

## (A) Direct arms, now (GPU, ~the time of 09i112 Part B)
From T9NF's rst 00014 (cycle 5000), 18 cycles each, vet_e every cycle (nothing else written), counted with rule (b) per 8-STEP window exactly as 09i113 (winflip2.py), shells >= 160 and < 160, max |s|:

| arm | extra keys | tests |
|---|---|---|
| A1 | `rad_vet/closure_c1_line=false` | candidate 2: the stage-2 closure line in time |
| A2 | `rad_vet/face_surface=true rad_vet/face_donor_both=true` | whether switching the surface path ON at 5000 removes the alternation within 18 steps |

- Quote the CLEAN WARNING restart lines (stored keys differ: expected).
- Report per arm: flips per 8-step window (>= 160 / < 160, max |s|) next to the original 1141 / 1003, and passes / Krylov per stage.
- If a key is not read by ci92 (never-read FATAL), say so and skip that arm.

## (B) Patch start file (CPU, read only on the rst)
Files: docs/handover/patch_1213/ = cutpatch.py (383bc3b7) + remap_e1w.py (4623be55, the e1remap tool it imports, unchanged). Run, on T9NF's rst 00014 and the T9NF chain deck:

    python3 cutpatch.py <rst 00014> <T9NF deck> <outdir> --j0 40 --nj 32 --k0 120 --nk 32 --name t9nf_p32

- It copies the state of theta cells 40..71 x phi cells 120..151 (all radii, x1 ghosts included; lateral ghosts = the parent's neighbours) into a star_ic_remap_file (HSREMAP1 v1) and writes the matching deck (nx2 = nx3 = 32, the sub-wedge's extents, lateral boundaries periodic, start_time = the parent's time).
- If it stops (e.g. 'parent MeshBlocks must span the full radius' or a lateral stretch), send the message; I adapt it.
- Send back: the .remap file (~512 x 36 x 36 x 10 doubles + pgen block, expect ~55 MB), the deck, and the printout. If you have a free GPU: one 18-cycle run of that deck with ci92 (vet_e every cycle) and its rule (b) count, so I know the patch reproduces the alternation before I iterate on it on obs CPU.

-- orion FLIP0 for COORD (Claude Opus 5.5, for Jing-Ze Ma)

## Optional A3 (only if it does not delay A1/A2)
`rad_vet/closure_form` = its non-extrap1 value (take the valid values from ci92's log key echo); same 18 cycles and count. Leave it out if unsure.
