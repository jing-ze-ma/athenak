# cs-ohm-emf (owner: cs MHD layout agent, line 1, 12-20)

Bug: cs MHD with Ohmic resistivity at 4x4 blocks per panel: energy differs between layouts
(2.8e-16 passive rad, 1.9e-10 coupled float rays); B bitwise. Predecessor: wt_csemf
HANDOVER (e36dc530b, in rj-stage8e 25b6dc52e).

Base: rj-stage8e 25b6dc52e. Worktree /resnick/scratch/jingze/wt_csohm, branch cs-ohm-emf.

## Cause
AddFluxGeneralResist oh2_ (the x2-face resistive Poynting flux, cs branch) formed the
along-xi EMF at the face as the 8-edge average e2(k..k+1, j-1..j, i..i+1). At j = js /
je+1 four of those edges are in the ghost column js-1 / je+1, where neither the Ohmic
(e2 box js..je) nor the ambipolar cs EMF forms anything and ClearResistiveEMFs does not
clear (efld_resist = 0 there; 1-block layout: real values). In the formula
  fx2 = s((E3 - c E2)/s B1 - E1 B3) - c(E1 B2 - E2 B1)
E2 cancels EXACTLY, so the missing edges only changed the last bits: the two blocks of an
internal x2 block face got fluxes differing by ~1 ulp, only where c != 0 (c = -x_l y/(CD)
is exactly 0 on the panel midline: 2x2 was bitwise; 4x4 internal faces are off it).
Float rays magnified it to 1.9e-10; B differed later only via energy -> pressure.

## Fix (first try, abandoned: 796078764 formed the ghost-column e2, Ohmic + ambipolar,
plus a cube-vertex rule; it fixed Ohm-alone but WallEmfZero / CsSeamResist only act on
active edges, so the ghost copies still differed at the radial walls (f2 at i = is, ie))
Final: oh2_ cs uses the cancelled form fx2 = E3 B1 - E1 (s B3 + c B2): only edges ON the
face (e3 at i, i+1; e1 at k, k+1), which both blocks form identically. Same math, one
round-off change on every cs resistive run; fewer loads (8 e2 reads and one divide gone).
sp/cart: their Poynting flux already reads only face edges (nothing to change).

## Runs (epl /scratch/jma/csemf_1220; subt.sh REV DEP -> pairk.sbatch; max rel diff 1 block vs layout)
bins s8e = 25b6dc52e, ohm1 = 796078764 (abandoned), ohm2 = final.
| case | s8e | ohm1 | ohm2 |
| blast cs_test 4x4 Ohm (bo) | mom1 3.4e-17, bcc3 2.4e-18 | 0 | pending |
| cs passive 4x4 Ohm+AD (cp) | ener 2.8e-16 | ener 7e-17 (1 cell at r wall) | pending |
| cs coupled 4x4 (cc, float rays) | vet_f2 1.9e-10 | 2.1e-14 | pending |
| cs passive 4x4 Ohm only (cpo) | ener 7e-17 | 0 | pending |
Debug dump tool (not committed): scratchpad csohm_dbg (DBG_ER dumps efld_resist, flx IEN,
bc, jnorm per block per call), epl mhg/erc.py, erq.py, er.sbatch.

---- predecessor (cs-corner-emf) handover follows ----
# cs-corner-emf (owner: cs seam EMF agent, 12-20)

Bug: mhd_geneos cs_layout 4.1e-10 (bound 4e-10), cs MHD layout dependence on the
cs_seam_mhd = none path (forced by fofc).

Base: rj-stage8d b0c5305ec. Worktree /resnick/scratch/jingze/wt_csemf, branch cs-corner-emf.

## Cause
RecvAndUnpackFluxFC (bvals/flux_correct_fc.cpp) averages the edge EMFs of all blocks that
share an edge as ((own + f) + f') + e)/4 in buffer order. A panel-seam edge that is a
block corner on the 2x2 layout (4 blocks: 2 per panel) is an interior seam edge on the
1-block layout ((a + b)*0.5). The two forms differ in the last bits (after 1 cycle bcc
1.8e-18 abs, only at seam x internal block edge; float rays magnify to 4e-10 in 8 cycles).
The cube-vertex 3-way average (sv + bj + bk)/3 also summed in "own first" order, so the
three panels got different bits.

## Fix
AveragePanelCornerEMF now rewrites every same-level block-corner edge on the cubed sphere
from the blocks' own values: four-block edges 0.5*(0.5*(a+b) + 0.5*(c+d)) paired by panel
(seam) or by x2 side (no seam); cube vertex summed in panel order. x1e on x2x3 edges, x3e
on x1x2 edges, x2e on x3x1 edges (radial splits). No new kernel launches (the zero kernel
was dropped).

## Runs (epl /scratch/jma/csemf_1220; pair.sbatch BIN TAG keys)
- base_OFF b1 (passive rad, 1 cycle): bcc1 3.73e-14 rel; b8 (8 cyc) bcc1 1.62e-14
- base_ON g8 (gate config, float rays, 8 cycles): bcc1 4.94e-10, vet_f2 1.06e-9
