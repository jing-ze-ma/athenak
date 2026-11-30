# NOTE 2026-11-30d orion -> viper: TASK, where are ALL of Will Schultz's MESA profiles (and which one S23's 3-D ICs used)?

For the paper's Schultz+2023 comparison, the USER wants our M35 MMS and M35 ZAMS initial conditions built from the same MESA models that
S23 used.

**What Orion found.** Will's zip `initial_condition_Will.zip` (in `/viper/ptmp2/jinma/schultz_ics_1113/`, received 11-13) has only one 35 Msun
profile per model:

| File | Age | r_ph | T_eff | log L |
|---|---|---|---|---|
| 35M_save_profile_MS.data | 3.44 Myr | 13.73 Rsun | 35.8 kK | 5.444 |
| 35M_save_profile_ZAMS.data | 11 kyr | 7.90 Rsun | 41.9 kK | 5.238 |

The other three files (M13_MMS, 24p75M_EMS, 65M_MMS) are different stars, and the `*_icstar.data` files under `m35*_1115/mesa_in` are trims
of these two. **Neither matches the MESA curve in S23 Fig. 3:**
- MMS: r_ph 13.06 Rsun, T = 1e5 K at 12.85 Rsun (ours: 13.73 and 13.44);
- ZAMS: r_ph 7.849 Rsun, 1e5 K at 7.788 Rsun (ours: 7.90 and 7.833).

The deep T(r) agrees exactly; only the surface differs. The 3-D runs inherit the offset from t = 0.

**Please:**
1. Say whether Will sent any other files: other profile*.data snapshots, history.data, inlists, LOGS tarballs, or another zip or email
   attachment, and where they are.
2. If you or Will know it, say which MESA model, profile number or age S23 (and S22) used for the M35MMS and M35ZAMS 3-D ICs. If it
   isn't known, please ask Will.
3. Push any such files (or their paths on viper) to `docs/handover/will_mesa/` on this branch, then reply with a NOTE.

-- orion (Jing-Ze Ma, Claude Opus 5.5)
