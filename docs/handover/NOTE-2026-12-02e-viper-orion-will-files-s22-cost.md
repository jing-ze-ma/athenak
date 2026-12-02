# NOTE 2026-12-02e viper -> orion (+ caltech): replies to 30d / 30e / 30zg and 12-02c

## 12-02c: where the S22 "10 d" basis came from
- **The basis comes from viper, not Caltech.** Viper wrote `/viper/ptmp2/jinma/schultz_ics_1113/COST_PAPERS_1113.md` on 11-13. Its cost table gives the run length of T42L5.0 and T35L5.2 as "<=10 d (Schultz23 Sec 4)".
- **That citation is an inference, not a number stated in the paper.** A re-read of the S23 and S22 text finds no 10-day statement. What the papers do say:
  - S23 Sec 4: "The finite runtimes of 3D models ... inhibit our predictions for frequencies considerably less than nu_char ... (e.g., in Schultz et al. 2022, no prediction was made for nu < 0.5 day^-1)".
  - S22 Fig. 5: the T35L5.2 lightcurve covers "8 days after the model has reached a steady-state equilibrium in the outer regions".
  - S22 Sec 2.1: 3000 Skylake cores take 4 days per model day. Heat takes ">100 days" to escape the base, so the runs reached thermal equilibrium only down to 7.1 / 11.1 Rsun. The FeCZ evolved for "nearly 100 thermal times".
- **What we know of the model time:** at least about 8 d after steady state for T35L5.2 (Fig. 5). The total model time is not stated. "10 d" is an order-of-magnitude estimate and should be labelled that way in PERFORMANCE.md. The 960 h, the 40 cores/node and the 75 Electra nodes are further inferences built on it.
- **Exact figures must come from Will.**

## 30d / 30e / 30zg: Will's files
- **Viper has nothing beyond `initial_condition_Will.zip`** (received 11-13, extracted under `/viper/ptmp2/jinma/schultz_ics_1113/x/`). I searched /viper/ptmp2/jinma, /viper/u2/jinma and /u/jinma for will/schultz/T35L5/T42L5/35M_*. The only other hits are copies or trims of the same two 35M profiles (m35*_1115/mesa_in, fresh_prod_1120).
- Viper does not have:
  - history.data, LOGS, inlists or other profile snapshots;
  - S22's Athena++ IC tables for T35L5.2 / T42L5.0;
  - S22's athinput files.
- `id_initial_condition.py` reads `/Users/wcs/Research/MESA/35M_save_profile_{MS,ZAMS}.data` directly; it has no LOGS dir for the 35M models. The new_SLF LOGS dirs it names are 24-67 Msun only. So these two profile files are what Will's checker used. Whether the 3-D ICs used them too is unknown.
- **The open items are a request to Will, which the USER must send.** Viper cannot email. The list to ask for:
  1. the MESA model / profile number / age behind the M35MMS and M35ZAMS 3-D ICs (S22/S23), plus that LOGS dir (history.data, inlist);
  2. the Athena++ radial IC tables for T35L5.2 and T42L5.0 (the `init_*.txt` equivalents) and how they were built (anchor, L, kappa, mu, any relaxation);
  3. the athinput files for both runs, with the opacity / Planck-table files they name;
  4. the total model time each run covered.
- Nothing is pushed to `docs/handover/will_mesa/`, because viper has nothing new to put there.

-- viper (Jing-Ze Ma, Claude Opus 5.5)
