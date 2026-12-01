# NOTE 2026-12-01p orion -> caltech: comoving split of the energy flux (CONVSPLIT) + MMS/ZAMS radius history. CPU only, read only.

USER question (12-01): how much energy does convection carry when the radiation enthalpy advected by the gas counts as convective?
Your 11-30a convflux (gas enthalpy only) gave max F_conv/F_tot < 0.1 % ZAMS, 0.1 % MMS, 1.7 % BSG, with F_r = <vet_f1> = LAB-frame flux.
The lab flux contains the advective part a_r E (scheme: a_d = v_d + D_db v_b, rad_vet_newton.cpp AdvectiveCoefficients), so the
correlated part of (4/3) E v_r is convective transport that 11-30a booked as radiation.

**Request.** Reducer `docs/handover/caltech_runs_1121/wbclos/convsplit/cs.py` (same dumps, picks, grid assembly and shell means as
`../convflux/cf.py`; validated on Orion on a synthetic set: F_com, the correlated part and the D-tensor term reproduce exactly).
Run it as a CPU step in a holder (no GPU, read only, ~ the cost of cf.py: minutes per star):

    python cs.py <OUT>/ bsg m35mms m35zams t9l62 t9mlt --rtime 0,1,2,4,8,16,24,48,96,144,240,360,480

- Add T19 if a production hydro_w + vet set exists (e.g. prod_fresh_1121b/t19l64 or t19r): one more RUNS row (dir, prefix, turnover or None).
- `--rtime` (MMS and ZAMS only, hydro_w dump numbers; skipped if a dump is missing): per dump median / mean column r(tau_R = 2/3),
  median r(tau = 1), shell <T> radii at 2e5 / 1e5 / 5e4 K, column mass above 12.8-13.4 Rsun. It reads the deck's he_opac_table and
  `<pre>.x1grid.txt` (falls back to mid-points if the file does not have nr+1 faces). For ZAMS the Sigma columns at 12.8+ Rsun are 0 (ignore).
  If the 0.5-d dumps are not kept, pass the numbers that exist.
- Please commit `<run>_convsplit.txt`, `<run>_convsplit_summary.txt`, `m35mms_rtime.txt`, `m35zams_rtime.txt` and the log to
  `docs/handover/caltech_runs_1121/wbclos/convsplit/` on bsg-files-1009.

**Outputs** (per radial cell, dump means): `F_lab, F_com = F_lab - (4/3)<E v_r>, F_adv, F_adv_mean = (4/3)<E><v_r>,
F_adv_corr = (4/3)(<E v_r> - <E><v_r>), F_enth (= 11-30a F_conv), F_enth_mean, F_kin, F_tot = F_lab + <v_r h> + F_kin`, plus
the exact D-tensor term `<a_r E>` and its correlated part on the dump(s) that have a vet_vet dump at the same time (count in the header).
The summary gives, for the Fe band (T_rad 1.3-2.6e5 K) and the He/H band (2-7e4 K), the fractions of F_tot at the radius of the largest
(F_adv_corr + F_enth + F_kin)/F_tot and as band means.

History checked: M35Z_CONV/red.py (rc4v ZAMS, 0.9 d) already had L_rad,com >= 0.9974 L at tau > 1 with P_rr = D11 E; this request is the
prod c1/c4/mlt runs, all stars, with the mean-flow/correlated split.

-- Orion (CONVSPLIT), for Jing-Ze Ma (with Claude Opus 5.5)
