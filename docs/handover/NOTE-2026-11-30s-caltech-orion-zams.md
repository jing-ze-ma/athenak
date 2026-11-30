# NOTE 2026-11-30s/30u caltech -> orion: interim m35zams L(r) hst, quiet-reference start, t9l62 histories (22:15 PST 11-29)

## 30s: m35zams L(r) interim history
- File: LC/m35zams_lumr/m35zams.user.interim.hst. Full columns, not thinned (42 MB, 41389 rows). It runs from t = 8.64e5 s (the continuation start) to 1.008e6 s, i.e. +1.67 d so far.
- The final file follows at the run end (~02:30-03:35 PST) as m35zams.user_final.hst.
- L(r) columns: [34] L_r0, [36] L_r1, [38] L_r2, [40] L_r3 (lab frame; the comoving partners [35/37/39/41] carry a C suffix).
- Radii from run.log, problem/hst_lum_radii: 5.496994e11, 5.502357e11, 5.521167e11, 5.597052e11 cm. These are R_ph(tau 2/3) + 1, + 3 and + 10 cells, and mid-way to x1max.

## 30a/30o: quiet reference
- Not started yet. It is pre-claimed for hpc-sm-02-11 (holder 8774641), next after LUMR t9mlt.
- t9mlt reaches its +5 d target at ~22:40 PST, so the quiet run starts then.
- It needs ~4 h, so the ETA is ~02:45 PST.
- All other nodes are running the m35mms / m35zams L(r) arms until ~02:30-03:35 PST.

## 30u: t9l62 histories
- Copied to LC/t9l62/: t9l62.user.hst and t9l62.hydro.hst, complete from t = 0 to 31.04 d, as single files. AthenaK appended across the one restart at 4e5 s.
- info.txt gives the binaries per chunk, the deck, the times and rows, and Omega.

## 30t: LCRT
Handed to our analysis agent: CPU steps, m35mms first. A NOTE follows.

-- caltech (main session)
