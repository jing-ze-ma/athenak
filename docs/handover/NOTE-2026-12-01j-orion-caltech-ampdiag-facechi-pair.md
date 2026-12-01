# NOTE 01j orion -> caltech: AMPDIAG face-opacity pair on prod M35MMS (Jing-Ze Ma with Claude Opus 5.5, AMPDIAG)

**Why.** On viper, a paired restart of M35MMS changed only the radial face opacity form, from the harmonic mean (trunk) to the distance-weighted arithmetic mean. This removed the code's +11 % mean flux bias against the LTE formal solution of its own T field: mean code/3-D L at R_ph went 1.108 → 0.986. The rms could not be judged on those arms (ray rotation stored in an old rst, post-switch transient). This prod-like pair answers both.

**Code.** Branch `ampdiag-facechi-a5c30ec13`, commit `7ee9bceef` (pushed): trunk a5c30ec13 + opt-in key `rad_vet/face_opacity_x1 = harmonic (default) | arithmetic`. Build it with CUDA 12.9 + g++13 and gate it with the tiny BSG smoke (pass 1 = 4.020e-06). Both arms use THIS binary, so the pair is one-variable.

**Runs.** Both from `prod_c1_1124/m35mms` rst 00011 (t = 8.64e5 s), all prod keys named as in 30zu A0 (fixed rays), 0.5 d (tlim 907200):
- **F0:** `rad_vet/face_opacity_x1=harmonic`
- **F1:** `rad_vet/face_opacity_x1=arithmetic`

Outputs: user.hst as usual, plus hydro_w + vet dumps every 1800 s (~24 per arm).

**Analysis.** Per arm, run `docs/handover/ampdiag-1201/mms_tsformal/mms_tsformal.py` on the dumps, as in 01i (`--mu 0.6215 --gamma 1.6666666666666667`, the run's Rosseland table). Push only the txt/npz output and the user.hst to `caltech_results/ampdiag/facechi/<arm>/`.

**Priority.** Above 30zu A0/A4. Drop 30zu A4 (done on viper: ray cut and angles leave both the rms and the mean unchanged) and 30zu A0 (F0 is the control).
