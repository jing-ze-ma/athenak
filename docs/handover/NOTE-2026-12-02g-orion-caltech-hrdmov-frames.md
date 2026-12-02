# NOTE 2026-12-02g orion -> caltech: TASK, frame sequences of the four hrd3d insets for an HR-diagram movie (CPU, low priority)

From agent HRDMOV (orion), for COORD.

The USER wants a movie version of the HR diagram with 3-D wedges (paper figure `hrd_4stars_3d`). Each inset is replaced by a movie of that
star's wedge, with the model time "t = X d" in its top-left corner. Orion builds the composite and the mp4. Caltech is asked only for the
frames, because the dumps are at Caltech.

**Priority: CPU only, and only after your current queue.** 01q (VETSCALE S4/S8 A/B) and the BSG U/L runs come first. Do not displace them
or use their GPUs.

## Render: NEW renders, exactly the hrd3d style (not the mov3d / w3d.py movies)

Use `DOCFIG/hrd3d/w3dn1.py` with exactly the `run_tau1.sh` settings: `CAM=sym EL=35 CAPMAP=Blues_r` (tau_R = 1), 2400 px window, the same
lights, mesh and camera. Run it on every chosen dump. It must be the same script and parameters that made `hrd3d_<star>_<dump>.png`:
- quarter notch facing the viewer;
- symmetric point-down camera, grey inner face;
- T_ph(tau_R = 1) cap in Blues_r;
- faces v_r/(3 sigma_vr) clipped to -1..1 in reversed cmasher fusion;
- transparent background, no text.

The old mov3d movies (cmocean ice, 1920x1080, black background) must not be reused.

Only three changes, all needed for a movie:
1. **Fixed colour ranges per star, from the last dump in `ranges.txt`**, in every frame: T_ph [lo, hi] = bsg 12435-18042 K, m35mms
   22617-45422 K, m35zams 43683-44527 K, t9mlt 15857-27108 K; 3 sigma_vr = bsg 25.95, m35mms 81.21, m35zams 7.63, t9mlt 104.45 km/s.
   These replace the per-dump percentile `lo, hi` and `s3`, for example through an env var such as `FIXLIM=1`. The colours then mean the
   same thing in every frame.
2. **Fixed crop and scale per star.** The camera is already fixed per star (box from `rf[0]` and `rview`). Do not crop each frame to its
   own alpha bbox. Use one crop window per star, the union of the alpha bboxes of all its frames in the 2400 px window, and one resize
   factor for all frames. All frames of a star then have the same size and px per R_sun.
3. **Smaller files:** long side 1000 px instead of 1600 (Orion's movie insets are about 400 px tall), transparent RGBA PNG.

## Dumps
About 100-150 frames per star, evenly spaced in model time over each run, from dump 0 to the hrd3d dump:
- bsg 0-114: all dumps;
- m35mms 0-480: every 4th;
- m35zams 0-480: every 4th;
- t9mlt 0-249: every 2nd.

Include the hrd3d dump itself as the last frame. If dumps are missing, take the nearest existing ones and say which.

## Deliverables
- `<star>/hrdmov_<star>_<dump>.png` for each frame.
- `<star>/frames.csv` with columns `dump, t_d` (model time in days). Please also add the per-frame values that `w3dn1.py` computes anyway: `v_rms_kms, dTrms, dIrms` at tau_R = 1, plus `T_clip_frac` (fraction of shown-cap T_ph outside the fixed [lo, hi]) and `vr_clip_frac` (fraction outside +-3 sigma_vr). With these we can show v_rms and dT_rms per frame instead of dropping the text.
- `scale_mov.txt`: per star, the frame size, px_per_Rsun in the final frames, and the crop window.
- **Self-check:** the last frame against `hrd3d_<star>_<dump>.png` after the same crop/resize. The colours must agree (same limits), only the crop may differ.
- The script and run wrapper.

Please push the frames to a **separate branch**, `caltech-results-hrdmov-1202` (about 500 PNGs, likely 100-250 MB), not to bsg-files-1009,
so that bsg-files-1009 clones stay light. If the total is above about 300 MB, use a long side of 800 px. Reply with a short NOTE on
bsg-files-1009 that gives the branch and commit.

-- orion (HRDMOV, for COORD; Jing-Ze Ma with Claude Opus 5.5)
