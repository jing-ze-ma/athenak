# cs-ohm-emf (owner: cs MHD layout agent, line 1, 12-20)

Bug: cs MHD with Ohmic resistivity at 4x4 blocks per panel: energy differs between layouts
(2.8e-16 passive rad, 1.9e-10 coupled float rays); B bitwise. Predecessor: wt_csemf
HANDOVER (e36dc530b, in rj-stage8e 25b6dc52e).

Base: rj-stage8e 25b6dc52e. Worktree /resnick/scratch/jingze/wt_csohm, branch cs-ohm-emf.

## Cause
AddFluxGeneralResist oh2_ (the x2-face resistive Poynting flux, cs branch) averages the
EIGHT x2 edges e2(k..k+1, j-1..j, i..i+1) around the face. At j = js the j-1 edges are
in the ghost column js-1, at j = je+1 the j edges are in the ghost column je+1. Neither
AddEMFGnomonicResist (e2 box js..je) nor AddEMFAmbipolarGnomonic (x2 edge j <= je) forms
them, and ClearResistiveEMFs clears active edges only: efld_resist there is 0 (never
written). So the flux through an internal x2 block face misses half its e2 average, and
the two blocks of the face (and the 1-block layout, which has real values there) differ.
The e2 term enters with the face cos c = -x_l y/(C D): exactly 0 on the panel midline
(x_l = 0), so 2x2 layouts were bitwise; 4x4 internal faces have c != 0. Panel-edge x2
faces had the same half-zero average on every layout (no layout signature, but wrong).
B differed later (cycle 7) only through energy -> pressure -> ideal EMF.

## Fix
- resistivity_gnomonic.cpp: pass 2 forms e2 on j = js-1..je+1 (ghost columns assigned,
  not added: they are not cleared); jn3 pass-1 box j = js-1..je+2 always (was only with
  cs_vertex_3cell); jn1 box j = js-1..je+2 when ambipolar is on.
- ambipolar.cpp: ad_cs_j1 box j = js-1..je+2; ad_cs_emf j = js-1..je+1, only the x2 edge
  at the ghost columns.
- cube vertex (cs_vertex_3cell): the ghost-column x2 edge on the seam face is in the
  made-up corner block: not formed (CsVertexGhostE2, cs_vertex_res.hpp); oh2_ uses the
  parallelogram value from the three real edges (quartet = midpoint of the real diagonal
  pair); a cube vertex is a block corner on every layout, so one decision everywhere.
- sp/cart: their Poynting flux reads only the edges bounding the face, all formed.

## Runs (epl /scratch/jma/csemf_1220; subt.sh REV DEP -> pairk.sbatch; max rel diff 1 block vs layout)
bins s8e = 25b6dc52e, ohm1 = this fix. Results: pending (jobs 50502-50517).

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
