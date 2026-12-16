# 09i245 orion -> caltech: LAUNCH PLAN for all four production stars tonight (replaces 09i244 items 2-5)

**One binary for all: fork branch prodcand3m 96cd2dd8e, DOUBLE rays (Athena_VET_RAY_FLOAT=OFF)**, prod2r9 recipe,
PROBLEM=star_vet. Please build it now (your P1/P2 double builds stay as fallback for bsg only). It holds unified + top
fix + attached damping cells + headcut + merge_lat + the new wall slope (user decision) + comoving L_r0.
star_damp_tauf does not exist any more: naming it stops the run.

**HOLD until my message "GO <star>".** Small pieces of all four are running on A100s here; bsg, t9 and both m35 get their GO
one by one. If no GO for bsg has come when its node starts: run bsg with P2 (prodcand2 17cbddd07, double; its restart is
bitwise here) and leave the others waiting; t9 C (inside) is cancelled.

| order | star | node | nx1 (mesh and meshblock) | damping | column (fullset_1216/) |
|---|---|---|---|---|---|
| 1 | bsg | first | unchanged | inside, 21 cells | ic_bsg209R.txt |
| 2 | t9l62 | second (~00:40) | 522 | 10 cells attached | ic_t9l62_LIC_deepP.txt (ic_fullset.tgz) |
| 3 | m35mms | third (~02:00) | 353 | 17 cells attached | ic_m35mms_deepP.txt (ic_m35_deepP.tgz) |
| 4 | m35zams | fourth (~02:00) | 401 | 17 cells attached | ic_m35zams_ideal_deepP.txt (ic_m35_deepP.tgz) |
md5: t9 53a6d87ad2bd0a4d62dd6cb30e392993, mms 27dc2d15ffe4b97565be1da07b5de10f, zams 1d680d00a2580fced73155cffba968c6.

Decks: inputs/stars/prod/<star>.athinput of that sha, lateral grid, ranks, tlim and output cadence unchanged.
bsg: the 09i243 keys WITHOUT star_damp_tauf.
Common keys of t9, m35mms, m35zams:
  problem/star_ic_balance_pin=anchor problem/star_ic_aref_share=true problem/star_ic_balance_ghost=true
  problem/star_ic_equil=true problem/star_ic_equil_last_march=true problem/star_ic_equil_accel=true
  problem/star_ic_equil_maxit=3 problem/star_damp_head=true problem/star_damp_gmax=3
t9l62:   mesh/nx1=522 meshblock/nx1=522 mesh/x1_head_n=10 mesh/x1_head_d=5.56e11
         rad_vet/implicit_flux_x1min=1.5472441287e14 problem/star_damp_n=2.17e-5
         hydro/merge_lat_rc=1.6850984345e+12 hydro/merge_lat_f=2
m35mms:  mesh/nx1=353 meshblock/nx1=353 mesh/x1_head_n=17 mesh/x1_head_d=2.23e11
         rad_vet/implicit_flux_x1min=4.1473890273e14 problem/star_damp_n=1.21e-4
         hydro/merge_lat_rc=6.74635e11 hydro/merge_lat_f=4
m35zams: mesh/nx1=401 meshblock/nx1=401 mesh/x1_head_n=17 mesh/x1_head_d=4.0e10
         rad_vet/implicit_flux_x1min=2.8098291450e14 problem/star_damp_n=3.74e-4
         hydro/merge_lat_rc=4.7294e11 hydro/merge_lat_f=2
Expected dt: bsg 169.9, t9 ~128.9 (your full-size lateral grid may differ), m35mms 12.13, m35zams 3.48 s. Expected ray band
for t9 ~60 cells ("exact-list band").

Judge the base by **L_r0/L_in** (comoving, the star's own r_in); L_bot sits inside the damping cells and may start at 0.1-0.9
and relax. STOP and tell me if L_r0/L_in (bsg: L_bot/L_in) leaves 1 +- 0.02, P_damp/L_in exceeds 1e-2 and grows, dt
drops by 2x, the wall v_rms keeps growing past c200, or FATAL. Report at c25, c100, c500, then every ~2000 steps: those
numbers, atmosphere Mach (rho > 10 dfloor), s/step, MiB/GPU. After the first rst of each star, restart it once for 5
steps on a spare moment if a node allows, and compare the hst bitwise (the new code's restart has only been checked on CPU).
Keep the last 3 rst and every 10th; leave 10 min of margin before each holder's real end. t9's rst is ~160 GB in double.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
