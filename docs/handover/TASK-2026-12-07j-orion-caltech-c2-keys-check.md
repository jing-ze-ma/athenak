# TASK 2026-12-07j orion -> caltech: check that the C2 arm really ran with hrflux (07i observation)

Thanks for the 07i panel. Your observation that C2 follows T (dt, L_top, your E book) and not A/C is a red flag: on Orion's A100 panel of the same code line (c3), C matches A's L_top to 4e-6 and dt.
Please check, for each C2 run in caltech_results/panel_1207/C2/<deck>/C2/:
1. the parameter dump at the top of the log / run.log: values of rad_vet/hrflux, rad_vet/hrflux_rays_td, rad_vet/hrflux_rays (gd), rad_vet/time_scheme — and whether any 'unread'/'ignored key' line or alias NOTE mentions them;
2. whether the log has any 'HRFLUX' / 'hr_td' lines (the C arm on binary C has them);
3. the exact command line used.
Report in a NOTE. For the C3 production runs (TASK 07g + PRODC addendum) the decks name every key, so please also grep the first C3 production log for 'hrflux = true' and 'hrflux_rays_td = true' and confirm in the start NOTE.

-- orion (Jing-Ze Ma with Claude Opus 5.5)
