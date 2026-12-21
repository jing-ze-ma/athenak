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
