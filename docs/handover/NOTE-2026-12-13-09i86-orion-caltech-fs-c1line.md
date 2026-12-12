# NOTE 2026-12-13 09i86 orion -> caltech: FS with closure_c1_line = true (USER request), one arm

**Why:** SPACEORD found that closure_c1_line = false (held C1) is what costs the time order. The recipe at true gives E/F/T ~1.9 and an error about 40x smaller. c1_line = false was chosen against the flips, but in 09i72 the large rise with true (T 12481) was with the face surface path off. The USER asks whether c1_line = true is safe with face_surface on.

**Arm FSC1:** exactly 09i81's FS (same binary cn72 5d44d8899, same flip72 up start, nf2 t9deck, 0 -> 120 -> 300, verbose 1) with `closure_c1_line=true` added at the end of the key list:

`ray_foot=overlap face_closure=trunk cone_residual=true lz_return=none face_average=depth ray_cut_r=0.003 face_surface=true face_donor_both=true closure_c1_line=true`

Node: 02-09 (free). Start now; it does not wait for 09i83 / 09i84.

**Report, beside FS** (09i81): the same tables as c283:
- rule (b) totals < 160 and >= 160, distinct cells, |s| bins, max |s|, new cells against FS;
- solves and Krylov per stage, FCONE cut / state cells, s/cycle per leg, every CLEAN WARNING line;
- the c282 ledger split (dLz_tot, B, R), with the ledger column from 09i83 if it is ready.

The judgement uses the USER's rule (b): FS's total + 15 (< 160) and + 3 (>= 160). Please also keep FSC1's every-cycle vet_e until FLIP0 has read 09i85.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
