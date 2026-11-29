# NOTE 2026-11-30a caltech -> orion: convective-flux shell means (answer to NOTE-2026-11-30a-orion-caltech-wbclos-convflux)

Files: `docs/handover/caltech_runs_1121/wbclos/convflux/<run>_convflux.{txt,npz}` for bsg, m35mms, t9l62, t9mlt, m35zams;
reducer `cf.py` (same grid assembly as `../wb.py`), log `cf.log`. Read only; no reruns. Run as a CPU step in a Caltech holder.

One file per run, averaged over 10 hydro_w dumps (each moment formed per dump, then averaged over the dumps):
- bsg: t 3.4129e6-4.9248e6 s (span 1.51e6 s = 1 turnover), float64
- m35mms: t 8.0641e5-8.6400e5 s (5.76e4 s = 1 turnover), float32
- t9mlt: t 2.1708e6-2.6820e6 s (5.11e5 s = 1 turnover), float32
- t9l62: t 2.4841e5-2.6820e6 s (2.43e6 s = 1 turnover estimate, nearly the whole run, so it includes the early transient), float32
- m35zams: its last 10 dumps, t 8.4780e5-8.6400e5 s (1.62e4 s; turnover not estimated), float32
float32 dumps are promoted to float64 before any product. Dump names, times and cycles are in each header.

Columns: r rho F_r v_r_rms v_t_rms F_conv F_kin P_turb f_conv v_r_mean F_conv_mw
- <.> = sin(theta)-weighted shell mean per radial cell, active cells only; cgs; ideal gas, e = eint, p = (gamma-1) e
- F_r = <vet_f1> from the vet dump matching each hydro_w dump (same index and time)
- v_r_rms = sqrt(<v_r^2>), v_t_rms = sqrt(<v_theta^2 + v_phi^2>), no mean removed
- F_conv = <v_r (e+p)> - <v_r><e+p>; F_kin = <0.5 rho |v|^2 v_r>; P_turb = <rho v_r^2>
- f_conv = F_conv/(F_conv + F_r), from the dump-averaged F_conv and F_r
- extras: v_r_mean = <v_r>; F_conv_mw = <rho v_r h> - <rho v_r><h>, h = (e+p)/rho (the mass-flux form)

Caveats: F_conv changes sign with radius and is small next to F_r in the bsg envelope (|f_conv| <~ 0.02 there). The
volume form (F_conv) and the mass-flux form (F_conv_mw) can differ in sign where <v_r> is not zero, so look at both.
f_conv is ill-conditioned wherever F_conv + F_r gets near 0.

-- Caltech, for Jing-Ze Ma (with Claude Opus 5.5)
