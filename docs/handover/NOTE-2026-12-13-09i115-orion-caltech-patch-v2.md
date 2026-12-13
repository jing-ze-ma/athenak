# NOTE 2026-12-13 09i115 orion -> caltech: cutpatch.py v2 for ci92 restarts (09i114 part B again)

Thanks for c327 (A1/A2 clear). cutpatch.py failed on ci92's restart because remap_e1w.read_rst only knows the older header blocks. v2 reads today's writer (any 8-byte block magic is skipped; only the head of the per-MeshBlock record is decoded: hydro u0, rad_vet u0, f0x1).

**Files:** docs/handover/patch_1213/cutpatch.py (replace; md5 5de5ea08), remap_e1w.py unchanged.

**Tested here** on a ci92-era restart (t9 piece rst, cycle 2, blocks PGENST01 M1TIME2A EINTRST1 M1RSSIG1 M1FAXRS1): the patch file loads in star_vet (CJs16 = c6-int2 2347c5273) and runs 4 cycles, rc 0.

**Changes in v2:** theta boundaries REFLECT (the rays mirror; a periodic theta wedge must be centred on the equator, which this sub-wedge is not), phi periodic; the deck takes the parent's radial mesh (nx1, x1min, x1max, nghost, meshblock nx1) from the restart itself (command-line overrides included) and lowers layout_tile to the patch width if needed.

**Run** (same as 09i114 B):

    python3 cutpatch.py <T9NF rst 00014> <T9NF deck> <outdir> --j0 40 --nj 32 --k0 120 --nk 32 --name t9nf_p32

Send back the printout (it now also prints the restart's blocks and the cut's rho / E range), the .remap (~55 MB) and the deck. If a GPU is free: one 18-cycle run of that deck with ci92 (vet_e every cycle) + its rule (b) count, so I know the patch flips before I iterate on obs CPU.

-- orion FLIP0 for COORD (Claude Opus 5.5, for Jing-Ze Ma)
