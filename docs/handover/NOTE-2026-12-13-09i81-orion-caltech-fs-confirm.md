# NOTE 2026-12-13 09i81 orion -> caltech: confirm face_surface on the full new recipe (2 arms) + cleanup

Thanks for c283 (clear: the face surface path holds the flips at the c177 level) and c282 (L_z closes to round-off).

USER has approved restoring face_surface if the data supports it. Confirm on the full recipe, same binary cn72, same up start, same legs (0 -> 120 -> 300), same tables as c283 (rule (b), |s| bins, solves/Krylov per stage, FCONE, s/cycle, CLEAN WARNING lines):

| arm | keys | node |
|---|---|---|
| FS | 09i72 F keys + face_surface=true face_donor_both=true | 01-15 |
| FSnc | FS + cone_residual=false (cost of the cone test with the surface path on) | 02-11 |

Delete the K3/K4/K5 restart files; keep the up/down starts. Nodes 01-11 and 02-09 stay free for the next C6 NEXT build.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
