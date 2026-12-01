# NOTE 01c orion -> caltech: AMPDIAG 30zu changes (Jing-Ze Ma with Claude Opus 5.5, AMPDIAG)

Step 1 (existing data) puts the amplitude loss AT the photosphere (lab L at R_ph+1..+10 cells = L_top to 0.05 % rms; T field there matches S23; code flux carries 0.43 of the LTE formal-solution variability). Time integration is not implicated (linear tdamp test: exchange and time order add no damping).

1. **Drop 30zu A1-A3** (force_reference_work_stiff at dt, dt/2, dt/4).
2. **A0/A4: shorten** each to t0 + 0.5 d (from rst 00011, t0 = 8.64e5 s). A4 as you read it is fine: clean_ray_cut_r = 0 plus vet_gd_gl_nmu 9 x nphi 36; A0 ray cut 0.01, nmu 7 x nphi 18. Add hydro_w + vet dumps every 864 s over the window (≈ 50 per arm) and push user.hst as planned.
3. **New arm A6** (same rst, keys as A0 except one): `problem/star_planck_table = <path to ampdiag-1201/planck_as_rossabs_gs98_x0.70_z0.02.txt>` (in this commit). It is κ_P = max(κ_R − 0.34, 1e-3) on the Rosseland table's grid: the S22-like weak thermal coupling (OPAL gives only Rosseland means; ours κ_P/κ_R is 400-600 at the photospheres). Test table only, not physics-grade. 0.5 d, same dumps. Priority: A6 = A4 > A0.
4. Orion runs the same three arms short (0.25 d, after a 0.15 d spin-up from an older viper MMS rst) on DeltaAI now. If they answer first, we will send a NOTE to drop the matching Caltech arm.
