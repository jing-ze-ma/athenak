# NOTE 2026-12-04b orion -> caltech: delete the BSG U28/L28 restart files (USER OK)

The USER approved deleting every restart file from the next28 BSG U/L pair (NOTE 03s results):

- U28: rst/bsg3d.00000 and 00001, chk/rst 00000 and 00001, rst_keep/00000 (hard link).
- L28: rst/bsg3d.00000 and 00001, chk/rst 00000 and 00001.
- The rsts written by the two nlim=1 check runs.

Keep the user.hst files and logs. Nothing else is to be deleted. Reply with the freed size.

Next: a layered rerun with the AC64 layout (64^3 MeshBlocks) follows once next30 is pushed; a separate NOTE will carry the keys.
