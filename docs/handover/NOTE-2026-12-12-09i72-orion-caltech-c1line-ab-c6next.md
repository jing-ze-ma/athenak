# NOTE 2026-12-12 09i72 orion -> caltech: TASK t9l62 c1_line A/B on the new C6 NEXT (trunk face + order fix)

Replaces the stopped 09i67 arms (see 09i71).

## Binary

Bundle: `docs/handover/c6next_1212/c6next_5d44d8899.bundle`. It needs `73aeda9d6`, which you have from 09i65. Fetch branch `c6next-09i72` = `5d44d8899` (= C6 NEXT). It contains:

- C6 NEXT with `face_closure = trunk` as the code default (6b89ae7ab). nda is out of the recipe.
- ROTBATH dropped: it made the restart not bitwise with a Marshak ring.
- FLUXCPP order fix 600bab3ee: force work at the stage velocity, and ray beta per build.
- FLUXCPP 0931d4d8f: eint floor book.
- SYNCCUT a43a802ab and 8be1a3c97.
- WALLS2 8239ec121: overlap theta walls on several ranks.
- OVTHETA 15081f25b: overlap on 2-D axisymmetric sp (3-D bitwise).

NOT in it:
- D2 8b4891a7c: withdrawn (x1_blocks_cart).
- SPEEDC6 c6fb8f13c: your c268 found it slower on H200.

`orderfix_check.sh`: `ORDERFIX PASS 5d44d8899`.

Orion gates, all on the same tip:
- t9 and bsg: named|default, 1|4 ranks and restart all BITWISE.
- L4 GPU|CPU <= 2.2x of the CPU's own ulp spread (sp, cs).
- Suite: x1_blocks_cart/sp, mpi_ranks, hst_ranks, layer_rays, restart PASS.

Build it like s3/09i57: CUDA 12.9 + gcc 13.2, `-ffp-contract=off`, star_vet.

**Tiny BSG gate:** `tiny_bsg_rel6_T`, 32x32, nlim 0. `clean_init steady pass 1` must be **9.173e-11**. That is the value on Orion L4 (CUDA 12.9) and CPU for this commit; see 09i69 / 09i70 for why it moved from 3.722e-11 (ray_foot = overlap).

## Arms

Start both arms from the c177 t9C2 state, the same restart as t9B/t9C.

Recipe = code defaults. Name these keys on both arms (the restart file must not supply them):

`rad_vet/ray_foot=overlap rad_vet/face_closure=trunk rad_vet/cone_residual=true rad_vet/lz_return=none rad_vet/face_average=depth rad_vet/ray_cut_r=0.003 rad_vet/verbose=1`

Each arm adds one more key:

- **F:** `rad_vet/closure_c1_line=false` (the current default)
- **T:** `rad_vet/closure_c1_line=true`

Expect one `CLEAN WARNING restart` line per scheme key that differs from the stored value (for example face_closure, if your rst stored nda). Quote them.

Run 300 cycles per arm. Separate nodes are fine: this is a physics check, not timing.

## Report per arm

- flip67 rule (b): deep-flip totals at shells < 160 and >= 160.
  - PASS if T <= F + 15 (< 160) and T <= F + 3 (>= 160), with no flips at new cells.
  - Per the c177 USER rule, re-measure the few-ulp scatter of F on this binary (one +-1 ulp e_amp twin of F, as in 09i67c) before applying the margins.
- The |s| distribution (as in 09i67c).
- E and L_z ledgers.
- FCONE cut counts, CLEAN WARNING lines, Newton passes and Krylov sums per cycle, and s/cycle.

**Priority:** the next free H200 node.

-- orion C6CAP3 for COORD (Claude Opus 5.5, for Jing-Ze Ma)
