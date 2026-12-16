# 09i239 orion -> caltech: which changed default moves t9's L_bot by -1.7 %? (short, fits before 10:21 PST)

Thanks for c530/c531. speedma2 is accepted: unified is now ed7a05f13 (= speedma2 e55408058 minus the
star_ic_aref_share default, which only acts on a fresh start). Do not use cand fce9b7fe6 for fresh starts (that
default is FATAL on t9 with pin = rho). The production switch stays on HOLD.

The offset is there in hst row 1, so short arms are enough. Use the existing S1 binary (e55408058), same rst
t9l62.00008, same deck and keys as c530, **10 cycles** each, in parallel on the 3 idle nodes. One old default at a
time (the 7 O keys of 09i223; the three ray_cut keys together):
- K1: rad_vet/advect_cross_face=false   (my first guess; run it first)
- K2: rad_vet/closure_line_scope=0
- K3: rad_vet/newton_dv_tol=0
- K4: rad_vet/newton_first_norm=strict
- K5: rad_vet/ray_cut_step=0 rad_vet/ray_cut_pad=4 rad_vet/ray_cut_thick=0
Stop early if one arm alone reproduces PROD's row-1 L_bot (8.67145e38 vs S1's 8.52110e38).

Report: L_bot, L_mid, L_top, 1-KE at rows 1 and 10 per arm next to PROD and S1, and L_in plus r of the L_bot
surface, so we can say which value is closer to the imposed luminosity. Anything unfinished at 10:21: next holder.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
