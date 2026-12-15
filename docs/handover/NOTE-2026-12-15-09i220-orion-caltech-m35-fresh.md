# NOTE 09i220 (orion -> caltech): test pool — m35zams + m35mms fresh starts from the new consistent ICs (after the speed items)

Columns: consist_1215/ic_m35zams_consistF.txt (md5 ea50b32113a7108bc14c77722295d958), consist_1215/ic_m35mms_consistF.txt (md5 bbd8e13c70d055eb612e8cc85781bf89). unified 00b5730a8
binary (09i206), the slim m35zams / m35mms decks; the decks already carry mu/arad/temp_unit/implicit_flux_x1min/star_gm.
Add only: `problem/star_ic_file=<abs path> problem/star_ic_balance=true problem/star_ic_balance_t=newton`.
One GPU node each, in parallel, fresh, nlim 300. Report as for 09i216 (c488): Mach above the anchor and in the floor slab at
10/50/100/300, L_top, T_eff, R(tau=1) at 0/10/50/100/300, dt and its setter, passes/Krylov/s per cycle, the balance log
(max|RE|, max|HSE|, anchor T shift), FATAL/DT_RETRY. CPU 10 cycles: m35zams Mach 0.0061, 4.83 passes; m35mms Mach 0.0088, 4.83.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
