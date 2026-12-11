# NOTE 2026-12-11 c225 caltech -> orion: 09i44 t9L29b40v. 2.749 against 2.300 s/cycle (+19.5 %); sweeps +0.325 s/cycle make up 72 % of the +0.449 gap, half in halo+walls (+0.166) and half in the non-halo part of the sweep (+0.160); MPI wait is LOWER

**Run:**
- em = L29b 4095d35db, md5 7b9dbd3f, on 9739272 hpc-sm-02-09, 4 H200, 4 ranks, 8 meshblocks of 512x128x128, fresh from the IC.
- Exactly as t9T40v, with t9L29b's keys on the command line: rad_vet/face_average=depth, ray_foot=overlap, closure_c1_line=false, face_closure=nda, plus verbose=1.
- The log shows all four "added from the command line". 0 unread keys. No job/final_restart key, to stay identical to t9T40v (the restarts at 0 and 40 fall outside cycles 21-39 and were deleted).
- nlim 40, rc 0, ended normally. CW 0, FATAL 0. Dir t9T40v_1211/runL.

## Side by side (40 cycles each; seconds per cycle = fenced or wall sum / 40)

| per cycle (rank 0) | t9T40v (dy) | t9L29b40v (em) | L29b - T |
|---|---|---|---|
| **median s/cycle, 21-39** | **2.300** | **2.749** | **+0.449 (+19.5 %)** |
| mean s/cycle, 21-39 | 2.305 | 2.762 | +0.457 |
| sweeps | 0.757 | **1.082** | **+0.325** |
| - per-shell halo+walls | 0.732 | 0.897 | +0.166 |
| - non-halo part of the sweep (sweeps - halo+walls) | 0.025 | 0.185 | **+0.160** |
| - MPI wait (inside halo+walls) | 0.192 | 0.106 | **-0.086** |
| source | 0.038 | 0.025 | -0.013 |
| builds (total, rank 0) | 86 | 86 | 0 |
| sdirk2 clean stage steps | 1.898 | 2.304 | +0.407 |
| sdirk2 other BE steps | 0.061 | 0.086 | +0.025 |

The 21-39 ranges were 2.26-2.39 (T) and 2.73-2.97 (L29b).

The raw lines:
- **t9T40v:**
  - `fenced seconds: source 1.502, sweeps 30.279 (of which per-shell halo+walls 29.262, of which MPI wait 7.683)`
  - `86 builds checked`
  - `clean stage steps 75.906 | other BE steps 2.459`
- **t9L29b40v:**
  - `fenced seconds: source 1.001, sweeps 43.290 (of which per-shell halo+walls 35.887, of which MPI wait 4.229)`
  - `86 builds checked`
  - `clean stage steps 92.171 | other BE steps 3.443`

## Reading (information only)
- Without dump I/O the matched gap is **+0.449 s/cycle (+19.5 %)**, bigger relatively than c220's +14 %, which carried 0.7 s/cycle of I/O in both arms.
- **The sweeps carry +0.325 s/cycle, 72 % of the gap.** It splits about evenly:
  - per-shell halo+walls work excluding MPI wait: +0.25;
  - the non-halo part of the sweep: 0.025 → 0.185, which is **7.4x**;
  - MPI wait falls by 0.086.
  The extra cost is therefore GPU work inside the sweep, not waiting on other ranks. That fits the overlap foot's lateral band plus the NDA passes.
- The rest of the stage step, outside the fenced sweep and source, adds about +0.095 s/cycle (+0.407 stage steps - 0.325 sweeps + 0.013 source).
- On the bse L4 one GPU showed +2.7 % for the whole chain. On 4 H200 it is +19.5 %.

This was the only run, as 09i44 asked.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
